"""Surveyed offset strip. Distances in metres. Positive/negative arm slopes differ."""

import numpy as np

ARM = (1.37, 1.25)
L = 1.2
A = (0.174, 0.093)


def center(x):
    return A[0] * np.minimum(x + ARM[0], 0.0) + A[1] * np.maximum(x - ARM[1], 0.0)


def distance(p):
    x, y = p[..., 0], p[..., 1]
    best = 3.95 - np.abs(x)
    for a, b in ((-3.95, -ARM[0]), (-ARM[0], ARM[1]), (ARM[1], 3.95)):
        slope = (center(b) - center(a)) / (b - a)
        for sign in [-1.0, 1.0]:
            v = center(a) + 0.45 * sign
            dx = np.clip((x - a + slope * (y - v)) / (1.0 + slope * slope), 0.0, b - a)
            best = np.minimum(best, np.hypot(x - a - dx, y - v - slope * dx))
    return np.where(abs(y - center(x)) > 0.45, -abs(best), best)


def tube(q, u):
    p, v, a = (q[:, :, i, :2] for i in range(3))
    h = 0.075
    bb = np.stack((p[:-1], p[:-1] + v[:-1] * h / 3, p[1:] - v[1:] * h / 3, p[1:]), axis=2)
    s = np.array([1.0] * 3 + [-1.0] * 3)[:, None]
    x = bb[..., 0] * s
    y = bb[..., 1] * s
    L = np.where(s > 0, ARM[1], ARM[0])
    m = np.where(s > 0, A[1], A[0])
    c = 0.45 - 0.1075 * np.hypot(1.0, m)
    tol = 1.0e-9
    # At each tick use a single upper supporting line. Both lower supports are mandatory.
    top = (y.max(-1) <= 0.3425 + tol) | ((y - m * (x - L) - c).max(-1) <= tol)
    if not (
        top.all()
        and x.min() >= -1.06
        and x.max() <= 3.8425 + tol
        and y.min() >= -0.3425 - tol
        and (m * (x - L) - y - c).max() <= tol
    ):
        return False
    pair_i, pair_j = np.triu_indices(6, 1)
    diff = bb[:, pair_i] - bb[:, pair_j]
    axis = diff.mean(2)
    axis /= np.maximum(1.0e-15, np.linalg.norm(axis, axis=-1, keepdims=True))
    if (diff * axis[:, :, None]).sum(-1).min() < 0.285 - tol:
        return False
    return bool(
        np.linalg.norm(a, axis=-1).max() <= 2.08 + tol
        and np.linalg.norm(v, axis=-1).max() <= 1.5 + tol
        and np.linalg.norm(v[:-1] + a[:-1] * h / 2, axis=-1).max() <= 1.5 + tol
        and np.linalg.norm(u, axis=-1).max() <= 8.0 + tol
    )
