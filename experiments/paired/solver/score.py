"""Plant-only audit. Rebuild every dispatch from its controls and charge its measured wall time."""

import numpy as np
from . import plant as H
from . import simulation as sim, elbows

pair_i, pair_j = np.triu_indices(6, 1)


def norm(a):
    return np.linalg.norm(a, axis=-1)


def roll(x, u):
    # explicit integration per 75 ms jerk command
    q = np.empty((len(u) + 1, 6, 3, 3))
    q[0] = x
    h = H.DT
    for k, j in enumerate(u):
        p, v, a = np.moveaxis(q[k], 1, 0)
        q[k + 1, :, 0] = p + h * (v + h * (a / 2 + h * j / 6))
        q[k + 1, :, 1] = v + h * (a + h * j / 2)
        q[k + 1, :, 2] = a + h * j
    return q


def dist(p, h):
    # Physical planar metrics, numerical nodes plus acceleration deviation from chords.
    # |a| <= 4*0.185*1.004/0.032 + 9.81 + .086 < 34 m/s^2.
    xy = p[:, :, :2]
    d0 = elbows.distance(xy)
    # 1-Lipschitz wall distance along the chord, then correct for curvature
    wall = ((d0[1:] + d0[:-1] - norm(np.diff(xy, axis=0))) / 2).min(1) - 34 * h * h / 8
    dw = d0.min(1)
    z = xy[:, pair_i] - xy[:, pair_j]
    r = z[:-1]
    d = z[1:] - r
    frac = np.clip(-(r * d).sum(2) / np.maximum(1e-30, (d * d).sum(2)), 0, 1)
    near = norm(r + d * frac[:, :, None])
    loc = np.unravel_index(near.argmin(), near.shape)
    pair = near.min(1) - 34 * h * h / 4
    dp = norm(z).min(1)
    bad = np.flatnonzero((dp < 0.27) | (dw < 0.1))
    return dict(
        pair_m=float(pair.min()),
        wall_m=float(wall.min()),
        sample_pair_m=float(dp.min()),
        sample_wall_m=float(dw.min()),
        min_pair_s=float((loc[0] + frac[loc]) * h),
        closest=[int(pair_i[loc[1]]) + 1, int(pair_j[loc[1]]) + 1],
        violate_s=float(bad[0] * h) if len(bad) else None,
        safe=bool(min(pair) >= 0.270 and min(wall) >= 0.100),
    )


def assess(case, q, u, snapshot, jerk, record, sub):
    goal = np.column_stack((case["goals"], np.full(6, 0.5)))
    park = q[-1].copy()
    park[:, 1:] = 0.0
    initial = H.reference(q, u)
    cut = len(initial) + 60
    n = record["ticks"] * 15
    dispatch = record["status"] == "dispatch"
    if dispatch:
        assert len(jerk) > 0
        path = roll(park, jerk)
        plan = H.reference(path, jerk, 16)
        ref = np.concatenate([initial, H.hold(park[:, 0], 60 + n), plan, H.hold(path[-1, :, 0], 300)])
    else:
        ref = np.concatenate([initial, H.hold(park[:, 0], 24000 - len(initial))])
    tr = H.track(case, ref, sub)
    if sub == 2:
        assert np.max(abs(tr[cut * sub] - snapshot)) < 1e-10
    t = H.HS / sub
    po = tr[:, :, :3]
    v = norm(tr[:, :, 3:6])
    a = norm(sim.accel(tr, np.arange(len(tr)) * t))
    ok = (norm(po - goal).max(1) <= 0.08) & (v.max(1) <= 0.08) & (a.max(1) <= 0.12)
    arrival = int(np.flatnonzero(~ok)[-1]) + 1
    done = bool(dispatch and arrival + round(0.30 / t) < len(tr) and arrival * t < 120)
    till = arrival if done else len(tr) - 1
    check = dist(po, t)
    stable = po[: till + 1, :3, 0].min(1) > po[: till + 1, 3:, 0].max(1) + 34 * t * t / 4
    exchange = int(np.flatnonzero(~stable)[-1]) + 1
    if done:
        assert cut * sub < exchange <= till
    # Sample the cubic reference at RK4 nodes and add a chord-defect bound for relative acceleration.
    p0, v0, a0, j0 = np.moveaxis(ref, 2, 0)
    h = (t * np.arange(sub))[None, :, None, None]
    rr = (p0[:, None] + h * (v0[:, None] + h * (a0[:, None] * 0.5 + h * j0[:, None] / 6))).reshape(
        -1, 6, 3
    )
    rr = np.concatenate([rr, ref[-1:, :, 0]])
    errs = norm((po + np.array(case["bias"]) - rr)[:, :, :2])
    gap = (34 + 2.08) * t * t / 8
    tube = errs.max() + gap
    radii = norm((po - rr)[:, :, :2])
    success = bool(done and check["safe"] and tube <= H.TRACK and v.max() <= 1.5 and a.max() <= 2.08)
    check.update(
        max_ref_error_mm=float(radii.max() + gap) * 1e3,
        track_mm=float(tube) * 1e3,
        pre_track_mm=float(errs[: cut * sub + 1].max() + gap) * 1e3,
        peak_v=float(v.max()),
        peak_a=float(a.max()),
        within=bool(v.max() <= 1.5 and a.max() <= 2.08),
        tube=bool(tube <= H.TRACK),
        finish_s=till * t if done else None,
        charged_s=till * t if success else 120.0,
        recovery_s=(exchange - cut * sub) * t if done else None,
        length_m=float(norm(np.diff(po[: till + 1], axis=0)).sum()),
        through_hold=float(norm(np.diff(po, axis=0)).sum()),
        safe_finish=success,
    )
    # Per-aircraft physical axial excursion from recovery decision. Use peak
    # until the terminal hold ends, giving a chord-defect band for the RK nodes.
    stop_index = cut * sub
    signs = np.array([1.0] * 3 + [-1.0] * 3)
    depth = np.max((po[stop_index, :, 0] - po[stop_index:, :, 0]) * signs, axis=0)
    check["physical_mm"] = (depth * 1000).tolist()
    check["chord_mm"] = 34 * t * t / 8 * 1000
    return check, po[:: sub * 15]
