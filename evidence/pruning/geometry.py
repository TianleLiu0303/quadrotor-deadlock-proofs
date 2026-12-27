"""First-exit certificates and constructive upper bounds for the paired encounters."""

from fractions import Fraction
from itertools import combinations, permutations
from math import ceil, floor, isqrt, lcm

import numpy as np

IDS = range(6)
PAIRS = tuple(combinations(IDS, 2))
SIGNS = (1, 1, 1, -1, -1, -1)
UM = 1_000_000


def orders(y, locked):
    constraints = [(i, j) if y[i] < y[j] else (j, i) for i, j in locked]
    assert all(y[i] < y[j] for i, j in constraints)
    return [p for p in permutations(IDS) if all(p.index(i) < p.index(j) for i, j in constraints)]


def scan_alert(z):
    """Run the eight-step heuristic with transverse repacking at every step."""
    x, y = z.T
    d = .285
    leaders = [x[:3].argmax(), 3 + x[3:].argmin()]
    masks = (np.arange(1, 64)[:, None] >> np.arange(6)) & 1
    advance = masks[masks[:, leaders].any(axis=1)] * SIGNS
    q = x + advance[:, None, :] * np.linspace(0, d / 2, 9)[None, :, None]
    gaps = np.sqrt(np.maximum(0, d**2 - (q[..., :, None] - q[..., None, :])**2))
    locked = [(i, j) for i, j in PAIRS if SIGNS[i] == SIGNS[j] or abs(x[i] - x[j]) < d]
    for p in orders(y, locked):
        levels = {p[0]: np.zeros(q.shape[:2])}
        for j in p[1:]:
            levels[j] = np.maximum.reduce([levels[i] + gaps[..., i, j] for i in levels])
        if (levels[p[-1]].max(axis=1) <= .685).any():
            return False
    return True


def exclude_faces(lo, hi, candidates, d, width, depth=0):
    """Eliminate every transverse order or bisect one closed axial interval."""
    gap = [[0] * 6 for _ in IDS]
    for i, j in PAIRS:
        dx = max(hi[i] - lo[j], hi[j] - lo[i])
        gap[i][j] = gap[j][i] = isqrt(max(0, d*d - dx*dx))
    live = []
    for p in candidates:
        height = {p[0]: 0}
        for j in p[1:]:
            height[j] = max(height[i] + gap[i][j] for i in height)
            if height[j] > width:
                break
        else:
            live.append(p)
    if live:
        k = max(IDS, key=lambda i: hi[i] - lo[i])
        pivot = (lo[k] + hi[k]) // 2
        assert lo[k] < pivot < hi[k] and depth < 90, "unresolved exit face"
        left, right = hi.copy(), lo.copy()
        left[k] = right[k] = pivot
        exclude_faces(lo, left, live, d, width, depth + 1)
        exclude_faces(right, hi, live, d, width, depth + 1)


def certify(start, goal, proposed_um=None):
    """Check a proposed reference bound, or derive the true middle-pair obstruction."""
    physical = proposed_um is None
    d, width = (270000, 700000) if physical else (285000, 685000)
    x, y = [[Fraction(float(t)) * UM for t in axis] for axis in start.T]
    assert all(2 * abs(t) <= width for t in y)
    assert all((x[i]-x[j])**2 + (y[i]-y[j])**2 >= d*d for i, j in PAIRS)
    a, b = [sorted(group, key=y.__getitem__)[1] for group in (range(3), range(3, 6))]
    middle = (d - (x[b] - x[a])) / 2
    if physical and middle <= 0:
        return 0.
    if not physical and proposed_um == 0:
        return 0.
    lead = [x.index(max(x[:3])), x.index(min(x[3:]))]
    center = round((x[lead[0]] + x[lead[1]]) / 2)
    strict = physical or proposed_um == floor(middle)
    cap = middle if strict else Fraction(proposed_um)
    assert 0 < cap and (physical or floor(cap) == proposed_um)
    offset = [38500 if strict else (24000 if i in lead else 0) for i in IDS]
    face = [center + SIGNS[i] * offset[i] for i in IDS]
    rear = [x[i] - SIGNS[i] * cap for i in IDS]
    lo = list(map(min, face, rear))
    hi = list(map(max, face, rear))
    for i in IDS:
        assert -1100000 < lo[i] < x[i] < hi[i] < 1100000
        assert SIGNS[i] * (goal[i, 0] * UM - face[i]) > 80000

    def close(i, j):
        # An open rear endpoint cannot realize an extremal gap of exactly d.
        dx = hi[i] - lo[j]
        return dx < d or (strict and dx == d and (SIGNS[i] < 0 or SIGNS[j] > 0))

    locked = [(i, j) for i, j in PAIRS if close(i, j) and close(j, i)]
    admissible = orders(y, locked)
    assert admissible and (not physical or len(admissible) == 4)
    for i in IDS:
        low, high = list(map(floor, lo)), list(map(ceil, hi))
        low[i] = high[i] = face[i]
        exclude_faces(low, high, admissible, d, width)
    return float(cap / 1000)


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def clear_point(a, b, p, radius):
    """Exact distance from a point to a segment in common integer units."""
    u, v = sub(b, a), sub(p, a)
    t, length = dot(u, v), dot(u, u)
    if t <= 0 or t >= length:
        w = v if t <= 0 else sub(p, b)
        return dot(w, w) >= radius**2
    return cross(u, v)**2 >= radius**2 * length


def clear_wall(a, b, c, d, radius):
    u, v, w = sub(b, a), sub(d, c), sub(c, a)
    det = cross(u, v)
    if det and all(min(0, det) <= t <= max(0, det) for t in (cross(w, v), cross(w, u))):
        return False
    return (clear_point(a, b, c, radius) and clear_point(a, b, d, radius)
            and clear_point(c, d, a, radius) and clear_point(c, d, b, radius))


def upper_bound(z, goal, path):
    """Verify a synchronized polygonal path, then compute its peak retreat in mm."""
    points = np.concatenate(([z], path, [goal]))
    scale = lcm(UM, *(float(t).as_integer_ratio()[1] for t in points.flat))

    def integer(t):
        n, d = float(t).as_integer_ratio()
        return n * (scale // d)

    rows = [[(integer(x), integer(y)) for x, y in frame] for frame in points]
    target = rows.pop()
    unit = scale // UM
    # Corridor centerline in micrometres, with a constant vertical half-width.
    spine = [(-3950000, -448920), (-1370000, 0), (1250000, 0), (3950000, 251100)]
    border = [(unit*x, unit*(y+s*450000)) for s in (1, -1) for x, y in spine[::s]]
    walls = list(zip(border, border[1:] + border[:1]))
    assert all(abs(x) < scale and abs(y) <= 342500*unit for x, y in rows[0])
    for a, b in zip(rows, rows[1:]):
        for p, q in zip(a, b):
            assert all(clear_wall(p, q, c, e, 107500*unit) for c, e in walls)
        for i, j in PAIRS:
            assert clear_point(sub(a[i], a[j]), sub(b[i], b[j]), (0, 0), 285000*unit)
    for p, g in zip(rows[-1], target):
        delta = sub(p, g)
        assert dot(delta, delta) <= (72500*unit)**2
    peak = max(SIGNS[i] * (rows[0][i][0] - row[i][0]) for row in rows for i in IDS)
    return 1000 * peak / scale
