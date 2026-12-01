"""Constant-jerk plant, motion seeds, and continuous Bézier hull bounds."""

from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss

from .geometry import EPS

DT = .075
FLIGHT_LIMITS = (1.50, 2.08, 8.0)
LOCAL_LIMITS = np.array([*FLIGHT_LIMITS[:2], 6.8])
SLOT_TICKS = 4


def norm(x):
    return np.linalg.norm(x, axis=-1)


def apply_jerk(state, jerk, dt):
    position, velocity, acceleration = np.moveaxis(state, -2, 0)
    return np.stack([position + dt * velocity + .5 * dt**2 * acceleration + dt**3 / 6 * jerk,
                     velocity + dt * acceleration + .5 * dt**2 * jerk,
                     acceleration + dt * jerk], axis=-2)


def rollout(initial, controls):
    states = [initial]
    for command in controls:
        states.append(apply_jerk(states[-1], command, DT))
    return np.stack(states)


def position_hull(states):
    p, v, a = np.moveaxis(states[..., :2], -2, 0)
    return np.stack((p[:-1], p[:-1] + DT / 3. * v[:-1],
                     p[:-1] + 2. * DT / 3. * v[:-1] + DT**2 / 6. * a[:-1], p[1:]), axis=1)


def wall_hull_bound(xyz, boxes, *, world_edge):
    xy = xyz[..., :2]
    lower, upper = xy.min(axis=1), xy.max(axis=1)
    center = xy.mean(axis=1)
    clearance = world_edge - np.abs(xy).max()
    for lo, hi in boxes:
        axis_bound = np.maximum((lo - upper).max(axis=-1), (lower - hi).max(axis=-1))
        delta = center - np.clip(center, lo, hi)
        normal = delta / np.maximum(1e-12, norm(delta))[..., None]
        support = np.sum(normal * np.where(normal >= 0, hi, lo), axis=-1)
        diagonal_bound = np.einsum('tkrc,trc->tkr', xy, normal).min(axis=1) - support
        clearance = min(clearance, np.maximum(axis_bound, diagonal_bound).min())
    return clearance


def pair_hull_bound(relative):
    """Use the best of the relative mean and coordinate separating directions."""
    direction = relative.mean(axis=1)
    direction /= np.maximum(1e-9, norm(direction))[..., None]
    diagonal = np.sum(relative * direction[:, None], axis=-1).min(axis=1)
    axis = np.maximum(relative.min(axis=1), -relative.max(axis=1)).max(axis=-1)
    return np.maximum(diagonal, axis)


@lru_cache(None)
def unit_profile(ticks):
    """Minimum squared jerk, with zero speed and acceleration at both ends."""
    remaining = ticks - 1 - np.arange(ticks)
    h = 1. / ticks
    terminal_map = np.vstack(((.5 * remaining**2 + .5 * remaining + 1. / 6.) * h**3,
                              (remaining + .5) * h**2, np.full(ticks, h)))
    jerk = terminal_map.T @ np.linalg.solve(terminal_map @ terminal_map.T, [1., 0., 0.])
    state = np.zeros((ticks + 1, 3))
    for k, u in enumerate(jerk):
        p, v, a = state[k]
        state[k + 1] = (p + h * v + .5 * h**2 * a + h**3 / 6. * u,
                        v + h * a + .5 * h**2 * u, a + h * u)
    np.testing.assert_allclose(state[-1], [1., 0., 0.], atol=1e-12, rtol=0.)
    state[-1] = [1., 0., 0.]
    midpoint_hull = state[:-1, 1] + .5 * h * state[:-1, 2]
    assert np.min(midpoint_hull) >= -1e-12
    hull = np.maximum(np.abs(state[:, 1]).max(), np.abs(midpoint_hull).max())
    return state, np.array([hull, np.abs(state[:, 2]).max(), abs(jerk).max()])


def local_duration(start, goal, *, quantum=SLOT_TICKS):
    distance = np.linalg.norm(goal - start)
    ticks = max(3, quantum)
    while np.any(distance * unit_profile(ticks)[1] / (ticks * DT)**np.arange(1, 4) > LOCAL_LIMITS):
        ticks += quantum
    return ticks


def minimum_jerk_controls(displacement, ticks):
    """Scale the unit rest-to-rest profile to physical displacements."""
    profile, _ = unit_profile(ticks)
    jerk = np.diff(profile[:, 2]) / ((ticks * DT)**2 * DT)
    return jerk[:, None, None] * displacement[None, :, :]


def integrate(initial, commands):
    commands = np.asarray(commands).reshape(-1, 3)
    if not len(commands):
        return initial[None].copy()
    a = np.cumsum(np.vstack((initial[2], DT * commands)), axis=0)
    v = np.cumsum(np.vstack((initial[1], DT * a[:-1] + .5 * DT**2 * commands)), axis=0)
    p = np.cumsum(np.vstack((initial[0], DT * v[:-1] + .5 * DT**2 * a[:-1] + DT**3 / 6 * commands)), axis=0)
    return np.stack((p, v, a), axis=1)


def s_curve_controls(delta, limits=FLIGHT_LIMITS):
    """A symmetric rest-to-rest profile quantized to the constant-jerk plant."""
    distance = float(np.linalg.norm(delta))
    if distance <= EPS:
        return np.zeros((1, len(delta)))
    speed, acceleration, jerk = np.asarray(limits) * [.985, .97, .95]
    ramp_limit = max(2, int(np.ceil(acceleration / (jerk * DT))) + 2)
    plateau_limit = max(2, int(np.ceil(speed / (acceleration * DT))) + 2)
    best = None
    for ramp in range(1, ramp_limit + 1):
        rise = ramp * DT
        for plateau in range(plateau_limit + 1):
            lead = (ramp + plateau) * DT
            cap = min(speed, acceleration * lead, jerk * rise * lead)
            coast = max(0, int(np.ceil((distance / cap - rise - lead) / DT)))
            amplitude = distance / (rise * lead * (rise + lead + coast * DT))
            ticks = 4 * ramp + 2 * plateau + coast
            candidate = (ticks, ramp * amplitude**2, ramp, plateau, coast, amplitude)
            if best is None or candidate < best:
                best = candidate
    _, _, ramp, plateau, coast, amplitude = best
    signs = np.repeat([1., 0., -1., 0., -1., 0., 1.],
                      [ramp, plateau, ramp, coast, ramp, plateau, ramp])
    return signs[:, None] * (amplitude / distance * delta)


def physical(world, trace, inputs):
    if not len(inputs):
        return world.clearance(trace[0, 0, :2]) >= world.radius
    hull = position_hull(trace[:, None])
    box_clearance = wall_hull_bound(hull, world.walls,
                                   world_edge=float(np.max(np.abs([world.lower, world.upper]))))
    boundary = min((hull - world.lower).min(), (world.upper - hull).min())
    if min(box_clearance, boundary) < world.radius - 1e-8:
        return False
    speed = max(np.linalg.norm(trace[:, 1], axis=1).max(),
                np.linalg.norm(trace[:-1, 1] + .5 * DT * trace[:-1, 2], axis=1).max())
    acceleration = np.linalg.norm(trace[:, 2], axis=1).max()
    jerk = np.linalg.norm(inputs, axis=1).max()
    return bool(np.all(np.array([speed, acceleration, jerk]) <= np.asarray(FLIGHT_LIMITS) + 1e-8))


def hull_for(trace):
    return position_hull(trace[:, None])[:, :, 0]


def stationary(point):
    return np.broadcast_to(point, (1, 4, 2)).copy()


def pad(hull, ticks):
    if len(hull) >= ticks:
        return hull[:ticks]
    last = np.broadcast_to(hull[-1, -1], (ticks - len(hull), 4, 2))
    return np.concatenate((hull, last))


def compatible(left, right, distance):
    ticks = max(len(left), len(right))
    a, b = pad(left, ticks), pad(right, ticks)
    # Broad phase in position space followed by a continuous separating bound.
    gap = np.maximum(a.min(axis=(0, 1)) - b.max(axis=(0, 1)),
                     b.min(axis=(0, 1)) - a.max(axis=(0, 1)))
    if np.max(gap) >= distance:
        return True
    return bool(pair_hull_bound(a - b).min() >= distance - 1e-9)


def arc_lengths(states, jerk, dt, order):
    """Integrate speed on each constant-jerk step."""
    nodes, weights = leggauss(order)
    velocity, acceleration = states[:-1, :, 1], states[:-1, :, 2]
    lengths = np.zeros(jerk.shape[:2])
    for node, weight in zip(nodes, weights, strict=True):
        t = .5 * (node + 1) * dt
        speed = np.linalg.norm(velocity + t * acceleration + .5 * t**2 * jerk, axis=-1)
        lengths += (.5 * dt * weight) * speed
    return lengths
