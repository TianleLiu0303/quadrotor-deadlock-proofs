"""Decentralized (synchronous) local cubic passing for two triplets in a laterally offset passage."""

import numpy as np
from scipy import sparse as sp
import clarabel as cb
from . import elbows
from hashlib import sha256

DT = 0.075
H = 4 * DT
R = 0.1075
D = 0.285
EPS = 1e-10


def digest(a):
    return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def geometry(n):
    eye = np.eye(n + 3)
    tau = np.arange(n * 4 + 1) * 0.25
    k = np.minimum(tau.astype(int), n - 1)
    u = (tau - k)[:, None]
    a, b, c, d = (eye[k + i] for i in range(4))
    p = (
        (1 - u) ** 3 * a
        + (3 * u**3 - 6 * u * u + 4) * b
        + (-3 * u**3 + 3 * u * u + 3 * u + 1) * c
        + u**3 * d
    ) / 6
    v = (-((1 - u) ** 2) * a + (3 * u * u - 4 * u) * b + (-3 * u * u + 2 * u + 1) * c + u * u * d) / 2
    return np.stack((p[:-1], p[:-1] + v[:-1] / 12, p[1:] - v[1:] / 12, p[1:]), axis=1)


# Rounded shape prior from the development map. Only one's own rank is evaluated.
# Coordinates are given along the direction of travel in units close to .27 m.
SHAPES = (
    np.array(
        [
            [
                [-21, -21],
                [-23, -10],
                [-21, -6],
                [-21, -6],
                [-19, -7],
                [-1, -16],
                [23, -17],
                [65, -19],
                [110, -21],
                [155, -22],
                [200, -24],
                [244, -26],
                [282, -27],
            ],
            [
                [-14, 6],
                [-10, 13],
                [-5, 22],
                [12, 35],
                [29, 35],
                [63, 31],
                [107, 25],
                [152, 19],
                [196, 14],
                [240, 8],
                [274, 3],
                [294, 1],
                [300, 0],
            ],
            [
                [-6, 33],
                [8, 35],
                [20, 35],
                [50, 34],
                [91, 33],
                [136, 32],
                [181, 31],
                [222, 30],
                [255, 30],
                [280, 29],
                [294, 28],
                [300, 27],
                [300, 27],
            ],
        ]
    )
    * 0.01
)


def parameters(i, poses):
    start, sign = poses[i]
    group = sorted((k for k in poses if poses[k][1] == sign), key=lambda k: sign * poses[k][0][1])
    a = max(p[0] for p, s in poses.values() if s > 0)
    b = min(p[0] for p, s in poses.values() if s < 0)
    return group.index(i), np.array([0.5 * (a + b), 0.0])


def warm(start, goal, rank, sgn, origin, mode, reverse=False):
    if reverse:
        rank = 2 - rank
    flip = np.array([sgn, sgn * (-1 if reverse else 1)])
    if mode == 2:
        # Fallback warm start only. Spread in x before using separate lateral lanes.
        # Every vehicle computes its own shape. The same SOCP and votes still apply.
        X = origin[0] - sgn * (0.25 + 0.375 * (2 - rank))
        Y = flip[1] * 0.167
        Z = X + sgn * 2.8
        parts = [np.tile(start, (3, 1))]
        for p, k in [([X, start[1]], 7), ([X, Y], 6), ([Z, Y], 12), ([Z, goal[1]], 6), (goal, 8)]:
            v = np.arange(1, k + 1)[:, None] / k
            parts.append(parts[-1][-1] + (np.array(p) - parts[-1][-1]) * (v * v * (3 - 2 * v)))
        return np.vstack(parts + [np.tile(goal, (2, 1))])
    core = SHAPES[rank] * flip + origin
    w = np.linspace(0, 1, 13)[:, None]
    core[:, 0] -= w[:, 0] * origin[0]
    a = np.array([-(D + 0.002) / 2, (rank - 1) * (D + 0.002)]) * flip + origin
    if mode == 0:
        # Warp early positions to match the actual axial lead or lag.
        core = core + np.maximum(0.0, 1.0 - 2.1 * w) ** 2 * (start - a)
    else:
        v = np.linspace(0, 1, 6)[1:, None]
        if mode == 3:
            v = np.array([0.5, 1.0])[:, None]
        extra = start + (a - start) * (v * v * (3 - 2 * v))
        core = np.concatenate([extra, core])
    core[:, 1] += elbows.center(core[:, 0])
    return np.vstack((np.tile(start, (3, 1)), core, np.tile(goal, (3, 1))))


def build(start, goal, n, sign, lock, wall, seed, lower):
    size = n + 3
    m = size * 2
    ns = size - 1
    B = np.eye(size)
    ds = [sp.kron(np.diff(B, n=r, axis=0), sp.eye(2), format="csr") for r in range(4)]
    P = sp.block_diag(
        (0.000003 * (ds[3].T @ ds[3]) / (H**5), sp.csc_matrix((ns + 2, ns + 2))), format="csc"
    )
    linear = np.r_[np.zeros(m), np.ones(ns), 60.0, 4.0e3]
    eq = sp.kron(B[[0, 1, 2, -3, -2, -1]], sp.eye(2))
    pos = np.vstack((np.tile(start, (3, 1)), np.tile(goal, (3, 1)))).ravel()
    yt = sign * ds[0][1::2]
    xt = sign * ds[0][::2]
    edge = elbows.ARM[1 if sign > 0 else 0]
    slope = elbows.A[1 if sign > 0 else 0]
    c = 0.45 - (R + 0.00003) * np.hypot(1.0, slope)
    hull = geometry(n)
    far = sign * (hull @ seed)[:, :, 0].mean(1) > edge + 0.03
    a = np.repeat(np.where(far, slope, 0.0), 4)
    values = np.repeat(np.where(far, c - slope * edge, wall), 4)
    selector = sp.csr_matrix(hull.reshape((-1, size)))
    upper = selector @ yt - sp.diags(a) @ selector @ xt
    A = [eq, -xt, xt, -yt, slope * xt - yt, upper]
    b = [
        pos,
        np.full(size, 1.05),
        np.full(size, 3.84),
        np.full(size, wall),
        np.full(size, c + slope * edge),
        values,
    ]
    cones = [cb.ZeroConeT(12), cb.NonnegativeConeT(size * 4 + len(values))]
    if lower > 0:
        # Cubic B-spline value at the third internal knot.
        row = (xt[3] + 4 * xt[4] + xt[5]) / 6.0
        A.append(row)
        b.append(np.array([sign * start[0] - lower]))
        cones.append(cb.NonnegativeConeT(1))
    guardA = sp.vstack(A[1:]).tocsr()
    guardb = np.concatenate(b[1:])
    if lock:
        A.append(-sign * ds[1][::2])
        b.append(np.zeros(ns))
        cones.append(cb.NonnegativeConeT(ns))
    fixed = sp.hstack([sp.vstack(A), sp.csc_matrix((sum(map(len, b)), ns + 2))])
    fixed = sp.vstack([fixed, sp.coo_matrix(([-1.0], ([0], [m + ns + 1])), shape=(1, m + ns + 2))])
    b.append(np.zeros(1))
    cones.append(cb.NonnegativeConeT(1))
    # E_i bounds the signed depth of every cubic Bernstein point in m.
    support = -selector @ xt
    nn = support.shape[0]
    extra = sp.hstack(
        (support, sp.csr_matrix((nn, ns)), sp.csr_matrix(-np.ones((nn, 1))), sp.csr_matrix((nn, 1)))
    )
    fixed = sp.vstack([fixed, extra])
    cones.append(cb.NonnegativeConeT(nn))
    b.append(np.full(nn, -sign * start[0]))
    diff = sp.vstack([ds[1], ds[1], ds[2], ds[3]], format="coo")
    nd = diff.shape[0] // 2
    matrix = sp.coo_matrix(
        (
            np.r_[diff.data, -np.ones(ns)],
            (
                np.r_[3 * (diff.row // 2) + 1 + diff.row % 2, 3 * np.arange(ns)],
                np.r_[diff.col, m + np.arange(ns)],
            ),
        ),
        shape=(3 * nd, m + ns + 2),
    ).tocsc()
    rhs = np.zeros((nd, 3))
    rhs[ns:, 0] = np.repeat([1.497 * H, 2.075 * H**2, 7.98 * H**3], [size - k for k in (1, 2, 3)])
    cc = [cb.SecondOrderConeT(3)] * nd
    hull = geometry(n)
    cfg = cb.DefaultSettings()
    cfg.verbose = False
    cfg.max_iter = 60
    cfg.max_threads = 1
    cfg.tol_gap_abs = 1e-7
    cfg.tol_gap_rel = 1e-7
    cfg.tol_feas = 1e-8
    grid = np.arange(n * 4)
    bufr = 0.00105 * np.minimum(1.0, (np.minimum(grid, grid[::-1]) / 6.0) ** 3)
    return locals()


def relative(m, cp, others):
    own = m["hull"] @ cp
    other = m["hull"][None] @ np.asarray(others)[:, None, :, :]
    rel = own[None] - other
    center = rel.mean(axis=2)
    dist = np.linalg.norm(center, axis=2)
    normal = center / np.maximum(dist[..., None], 1e-14)
    test = np.sum(rel * normal[:, :, None], axis=-1).min()
    return own, other, rel, dist, normal, test


def step(m, cp, others):
    """Only one agent's controls, length and depth epigraphs and one local slack."""
    own, other, rel, dist, normal, old = relative(m, cp, others)
    a, t = np.nonzero(dist < 0.85)
    nr = len(t) * 4
    vec = normal[a, t]
    mid = 0.5 * (own[t] + other[a, t])
    sep = (mid * vec[:, None, :]).sum(-1)
    motion = rel[a, t, 3] - rel[a, t, 0]
    transverse = np.abs(motion[:, 1] * vec[:, 0] - motion[:, 0] * vec[:, 1])
    margin = 0.00003 + m["bufr"][t] * np.minimum(1.0, (transverse / 0.039) ** 2)
    axis = sep + (D + margin[:, None]) / 2.0
    k = t // 4
    weights = m["hull"][t[:, None, None], np.arange(4)[None, :, None], k[:, None, None] + np.arange(4)]
    coefs = -weights[:, :, :, None] * vec[:, None, None, :]
    width = len(m["linear"])
    cols = 2 * (k[:, None, None] + np.arange(4)[:, None]) + np.arange(2)
    values = np.c_[coefs.reshape(nr, 8), -np.ones(nr)]
    indices = np.c_[np.repeat(cols.reshape(-1, 8), 4, axis=0), np.full(nr, width - 1)]
    A = sp.csr_matrix((values.ravel(), indices.ravel(), np.arange(nr + 1) * 9), shape=(nr, width))
    A = sp.vstack([m["fixed"], A, m["matrix"]], format="csc")
    b = np.concatenate(m["b"] + [-axis.ravel(), m["rhs"].ravel()])
    cone = m["cones"] + [cb.NonnegativeConeT(nr)] + m["cc"]
    s = cb.DefaultSolver(m["P"], m["linear"], A, b, cone, m["cfg"]).solve()
    if str(s.status) not in ("Solved", "AlmostSolved", "InsufficientProgress"):
        return cp, 10.0, 0.0
    ans = np.array(s.x[: m["m"]]).reshape(-1, 2)
    return ans, s.x[-1], s.solve_time


def local_vote(m, cp, peers):
    diff = [np.diff(cp, n=k, axis=0) / H**k for k in (1, 2, 3)]
    ok = (
        abs(cp[:3] - m["start"]).max() < 1e-9
        and abs(cp[-3:] - m["goal"]).max() < 1e-9
        and (m["guardA"] @ cp.ravel() - m["guardb"]).max() < 1e-8
        and all(np.linalg.norm(x, axis=1).max() <= cap for x, cap in zip(diff, [1.5, 2.08, 8.0]))
        and (not m["lock"] or (diff[0][:, 0] * m["sign"]).min() >= -1e-8)
    )
    pair = relative(m, cp, peers)[-1]
    return bool(ok and pair >= D + 1.0e-6), float(pair)
