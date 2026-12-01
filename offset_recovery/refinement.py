"""Convex smoothing with exact jerk dynamics and Bézier half-space constraints."""

from dataclasses import dataclass
from functools import lru_cache
import time

import clarabel
import numpy as np
from scipy import sparse

from .dynamics import DT, FLIGHT_LIMITS, position_hull

PAIR_MARGIN = .203
WALL_MARGIN = .102
TRUST_M = .11
LIMITS = FLIGHT_LIMITS
CROSS_GUARD = .205
DIRECTIONS = np.vstack([np.eye(2), -np.eye(2)])


def relative_normal(a, b):
    relative = a - b
    direction = relative.mean(axis=1)
    direction /= np.maximum(np.linalg.norm(direction, axis=-1, keepdims=True), 1e-12)
    clearance = np.einsum('tkd,td->tk', relative, direction).min(axis=1)
    return direction, clearance


def by_tick(*components):
    steps = components[0].shape[0]
    order = np.arange(steps * len(components)).reshape(-1, steps).T.ravel()
    return sparse.vstack(components, format='csr')[order]


@dataclass
class Operators:
    dimension: int
    dynamics: sparse.spmatrix
    hull: tuple
    cone_matrix: sparse.spmatrix
    cone_rhs: np.ndarray
    cones: tuple


@lru_cache(maxsize=32)
def operators(steps, speed_limit=LIMITS[0]):
    n = (steps + 1) * 6 + steps * 2
    selectors = sparse.eye(n, format='csr')
    xyz = np.arange((steps + 1) * 6).reshape(steps + 1, 3, 2)
    p, v, a = (tuple(selectors[xyz[:, order, d]] for d in range(2)) for order in range(3))
    u = tuple(selectors[np.arange((steps + 1) * 6 + d, n, 2)] for d in range(2))
    eq = []
    position = []
    velocities = []
    for P, V, A, U in zip(p, v, a, u, strict=True):
        eq.extend((P[1:] - P[:-1] - DT * V[:-1] - DT**2 / 2. * A[:-1] - DT**3 / 6. * U,
                   V[1:] - V[:-1] - DT * A[:-1] - DT**2 / 2. * U,
                   A[1:] - A[:-1] - DT * U))
        position.append(by_tick(P[:-1], P[:-1] + DT / 3. * V[:-1],
                                P[:-1] + 2. * DT / 3. * V[:-1] + DT**2 / 6. * A[:-1], P[1:]))
        velocities.append(sparse.vstack((V, V[:-1] + DT / 2. * A[:-1]), format='csr'))
    matrices, rhs, cones = [], [], []
    for (x, y), bound in zip((velocities, a, u), (speed_limit, *LIMITS[1:]), strict=True):
        count = x.shape[0]
        matrices.append(by_tick(sparse.csr_matrix((count, n)), -x, -y))
        rhs.append(np.tile([bound, 0., 0.], count))
        cones.extend(clarabel.SecondOrderConeT(3) for _ in range(count))
    return Operators(n, sparse.vstack(eq, format='csr'), tuple(position),
                     sparse.vstack(matrices, format='csr'), np.concatenate(rhs), tuple(cones))


class Constraints:
    def __init__(self, ops):
        self.x, self.y = ops.hull
        self.matrices = []
        self.bounds = []

    def project(self, ticks, normals, bounds):
        """Apply a half-space to the four cubic control points of each tick."""
        if not len(ticks):
            return
        idx = (4 * ticks[:, None] + np.arange(4)).ravel()
        normal = np.repeat(normals, 4, axis=0)
        self.matrices.append(self.x[idx].multiply(normal[:, :1]) + self.y[idx].multiply(normal[:, 1:]))
        self.bounds.append(bounds.ravel())


def wall_planes(own, walls, cones, *, trust=TRUST_M, margin=WALL_MARGIN):
    center = own.mean(axis=1)
    for lo, hi in walls:
        delta = center - np.clip(center, lo, hi)
        diag = delta / np.maximum(np.linalg.norm(delta, axis=-1, keepdims=True), 1e-12)
        ns = np.concatenate((np.broadcast_to(DIRECTIONS, (len(own), 4, 2)), diag[:, None]), axis=1)
        support = np.sum(ns * np.where(ns >= 0, hi, lo), axis=-1)
        clearance = np.einsum('tfc,tkc->tfk', ns, own).min(axis=-1) - support
        pick = clearance.argmax(axis=-1)
        rows = np.arange(len(own))
        normal = ns[rows, pick]
        ticks = np.flatnonzero(clearance[rows, pick] < margin + trust * abs(normal).sum(axis=1))
        cones.project(ticks, -normal[ticks],
                      -np.broadcast_to((support[rows, pick][ticks] + margin)[:, None], (len(ticks), 4)))


def peer_planes(own, peers, first, cones, *, separation=PAIR_MARGIN, axis_support=False,
                trust=TRUST_M):
    for offset, advertised in peers:
        lo = max(first, offset)
        hi = min(first + len(own), offset + len(advertised))
        if lo >= hi:
            continue
        ego, peer = own[lo - first:hi - first], advertised[lo - offset:hi - offset]
        normal, clearance = relative_normal(ego, peer)
        if axis_support:
            delta = ego - peer
            signs = np.sign(delta.mean(axis=1))
            projections = (delta * signs[:, None]).min(axis=1)
            axis = projections.argmax(axis=1)
            best_axis = projections[np.arange(len(axis)), axis]
            use_axis = best_axis > clearance
            normal[use_axis] = (np.eye(2)[axis] * signs)[use_axis]
            clearance = np.maximum(clearance, best_axis)
        # Each peer keeps half the existing clearance above the shared margin.
        # The coordinate-wise trust region already enforces that half-space
        # when all four reference projections have sufficient slack.
        ticks = np.flatnonzero(clearance < separation + 2. * trust * abs(normal).sum(axis=1))
        midpoint = .5 * np.einsum('tjd,td->tj', ego[ticks] + peer[ticks], normal[ticks])
        cones.project(ticks + lo - first, -normal[ticks], -midpoint - .5 * separation)


def keep_crossing_windows(own, axis, lane, window, cones):
    """Keep the original no-entry sides of the two reserved crossing cells."""
    first, last = window
    indices = np.arange(max(0, first), min(last, len(own)))
    for crossing in (-lane, lane):
        for side in (-1., 1.):
            offset = side * (own[indices, :, axis] - crossing)
            outer_side = indices[(offset >= CROSS_GUARD - 1e-10).all(axis=1)]
            normal = np.tile(-side * np.eye(2)[axis], (len(outer_side), 1))
            cones.project(outer_side, normal, np.full((len(outer_side), 4), -CROSS_GUARD - side * crossing))


def optimize_segment(states, neighbors, walls, *, first=0, reservation=None,
                     separation=PAIR_MARGIN, axis_support=False, length_weight=0.,
                     local_constraints=None, trust=TRUST_M, tracking_weight=110.,
                     wall_margin=WALL_MARGIN, limit_scale=1., speed_limit=LIMITS[0]):
    """Fit one aircraft with exact dynamics and continuous convex constraints."""
    start = time.perf_counter()
    steps = len(states) - 1
    own = position_hull(states)
    ops = operators(steps, speed_limit)
    dims = ops.dimension
    boundary = np.r_[np.arange(6), np.arange(steps * 6, (steps + 1) * 6)]
    initial = sparse.eye(dims, format='csr')[boundary]
    equal = sparse.vstack((ops.dynamics, initial), format='csr')
    zeros = np.r_[np.zeros(ops.dynamics.shape[0]), states[[0, -1], :, :2].ravel()]

    restrictions = Constraints(ops)
    wall_planes(own, walls, restrictions, trust=trust, margin=wall_margin)
    peer_planes(own, neighbors, first, restrictions, separation=separation, axis_support=axis_support,
                trust=trust)
    if reservation is not None:
        axis, lane, crossing_window = reservation
        keep_crossing_windows(own, axis, lane, (crossing_window[0] - first, crossing_window[1] - first),
                              restrictions)
    if local_constraints is not None:
        local_constraints(own, restrictions)
    lifetime = [ops.hull[0], ops.hull[1], -ops.hull[0], -ops.hull[1]]
    reference = [own[..., 0], own[..., 1], -own[..., 0], -own[..., 1]]
    upper = sparse.vstack(lifetime + restrictions.matrices, format='csr')
    available = np.concatenate([value.ravel() + trust for value in reference] + restrictions.bounds)

    # Anchor guidance is soft. The whole trajectory can carry nonzero velocity
    # through an anchor while the peer and obstacle half-spaces remain hard.
    targets = np.zeros_like(states[..., :2])
    targets[:, 0] = states[:, 0, :2]
    desired = np.r_[targets.ravel(), np.zeros(2 * steps)]
    weights = np.r_[np.tile([tracking_weight, tracking_weight, .6, .6, .08, .08], steps + 1),
                    np.ones(2 * steps)]
    objective = sparse.diags(2. * DT * weights, format='csc')
    linear = -2. * DT * weights * desired
    matrix = sparse.vstack((equal, upper, ops.cone_matrix), format='csc')
    rhs = np.concatenate((zeros, available, limit_scale * ops.cone_rhs))
    cones = [clarabel.ZeroConeT(len(zeros)), clarabel.NonnegativeConeT(len(available)), *ops.cones]
    if length_weight:
        # At the integration grid, minimize the convex sum of displacement norms.
        # The executed cubic arc length is measured separately.
        x, y = (h[3::4] - h[::4] for h in ops.hull)
        length_vectors = by_tick(sparse.csr_matrix((steps, dims)), -x, -y)
        no_radius = sparse.csr_matrix((steps, steps))
        radii = by_tick(-sparse.eye(steps, format='csr'), no_radius, no_radius)
        matrix = sparse.vstack((sparse.hstack((matrix, sparse.csc_matrix((matrix.shape[0], steps)))),
                                sparse.hstack((length_vectors, radii))), format='csc')
        rhs = np.r_[rhs, np.zeros(3 * steps)]
        cones.extend(clarabel.SecondOrderConeT(3) for _ in range(steps))
        objective = sparse.block_diag((objective, sparse.csc_matrix((steps, steps))), format='csc')
        linear = np.r_[linear, np.full(steps, length_weight)]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.tol_feas = 2e-8
    result = clarabel.DefaultSolver(objective, linear, matrix, rhs, cones, settings).solve()
    if str(result.status) not in ('Solved', 'AlmostSolved'):
        raise RuntimeError(f'Aircraft-local trajectory optimization failed ({result.status}).')
    return np.asarray(result.x[:dims]), time.perf_counter() - start, float(result.solve_time)
