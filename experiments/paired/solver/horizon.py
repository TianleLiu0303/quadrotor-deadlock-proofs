"""Branch-specific synchronous horizon proposals for a pair of three-aircraft queues."""

import numpy as np
from math import ceil
from .peer import H, D, warm, parameters

V, A, J = 1.5, 2.08, 8.0


def timing(packets, origin, proof, arm):
    # All agents have identical full-group packets. No truth, outcome or trial identifiers.
    s = np.array([d for p, d, g in packets])
    x = np.array([p for p, d, g in packets])
    goals = np.array([g for p, d, g in packets])
    gap = min(x[s < 0, 0]) - max(x[s > 0, 0])
    side = np.mean(s * (x[:, 1] + 0.10 * goals[:, 1]))
    mirror = bool(side < 0)
    outside = [
        j
        for j in range(6)
        if parameters(j, {i: (p, d) for i, (p, d, g) in enumerate(packets)})[0] == (2 if mirror else 0)
    ]
    pick = max(outside, key=lambda j: (s[j] * (x[j, 0] - origin[0]), -j))
    delta = proof["um"] * 1.0e-6 if proof else 0.0
    flexible = bool(proof or (arm in ("gap_var", "gap_prior", "gap_max") and gap < D + 0.010))
    setbacks = np.zeros(6)
    setbacks[pick] = delta
    progress = s * (goals[:, 0] - x[:, 0])
    assert min(progress) >= V * V / A
    # Necessary nominal duration within a trial forcing the selected retreat.
    turns = np.cbrt(6 * setbacks / J)
    lower = turns + (progress + setbacks) / V + V / A
    # Both policies may pre-advance the middle rank in the initial guess.
    # On the gap arm the estimated deficit carries NO certificate or hard cut.
    suggestion = delta if arm == "variable" else (max(0.0, D - gap) if arm == "gap_var" else 0.0)
    push = float(J * H**3 / 6.0 if arm == "gap_max" else min(suggestion, J * H**3 / 6.0))
    # Proposal allowance for jerk ramps and maneuvering, not part of the bound.
    target = float(max(lower)) + A / J + (4 if arm == "gap_prior" else 3) * H
    first = max(15, min(17, ceil(target / H)))
    return dict(
        push=push,
        first=first,
        mirror=mirror,
        pick=pick,
        lb_s=float(max(lower)),
        target=target,
        flexible=flexible,
        delta=delta,
        gap=float(gap),
    )


def proposals(t):
    f = t["mirror"]
    n = t["first"]
    free = t["flexible"]

    def trial(count, relaxed, other=False, budget=12):
        return (10 * count + int(relaxed), False, not f if other else f, budget)

    # Increasing grid on the nominated branch, then alternative branch and mirror.
    return [
        trial(n, free),
        trial(n + 1, free, budget=14),
        trial(16, not free),
        trial(16, True, True),
        trial(17, True, True),
    ]


def seed(start, goal, rank, sgn, origin, n, mirror):
    c = warm(start, goal, rank, sgn, origin, 3, mirror)
    # Shorten the prealignment or merge a repeated station of the common seed.
    if n == 15:
        return np.delete(c, [3, 4, 8], axis=0)
    return np.delete(c, np.arange(3, 3 + 18 - n), axis=0)
