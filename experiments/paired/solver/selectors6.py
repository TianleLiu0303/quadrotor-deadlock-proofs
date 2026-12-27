"""All selectors receive exactly the same six state packets. No optimizer output is used."""

import itertools
import numpy as np


def rule(poses, arm):
    if arm == "free":
        return True
    if arm == "restricted":
        return False
    order = [
        i
        for sign in (1, -1)
        for i in sorted([j for j in poses if poses[j][1] == sign], key=lambda k: poses[k][0][1])
    ]
    x, y = np.asarray([poses[i][0] for i in order]).T
    d = 0.285
    if arm == "rank":
        return bool(np.min(x[3:] - x[:3]) < d)
    assert arm == "scan"
    # Try every longitudinal coalition containing at least one leader.
    s = np.array([1, 1, 1, -1, -1, -1])
    leaders = [np.argmax(x[:3]), 3 + np.argmin(x[3:])]
    mask = (np.arange(1, 64)[:, None] >> np.arange(6)) & 1
    mask = mask[np.any(mask[:, leaders], axis=1)]
    xx = x[None, None, :] + s * mask[:, None, :] * np.linspace(0.0, d / 2, 9)[None, :, None]
    f = np.sqrt(np.maximum(0.0, d * d - (xx[:, :, :, None] - xx[:, :, None, :]) ** 2))
    # Merge the two orders, keeping any initially locked pair in y-order.
    locked = [(i, j) for i in range(6) for j in range(6) if y[i] < y[j] and abs(x[i] - x[j]) < d]
    for place in itertools.combinations(range(6), 3):
        a, b = iter(range(3)), iter(range(3, 6))
        p = [next(a) if i in place else next(b) for i in range(6)]
        if any(p.index(i) > p.index(j) for i, j in locked):
            continue
        base = [np.zeros(xx.shape[:2])]
        for j in range(1, 6):
            base.append(np.maximum.reduce([base[k] + f[:, :, p[k], p[j]] for k in range(j)]))
        if np.any(np.max(base[-1], axis=1) <= 0.685):
            return False
    return True
