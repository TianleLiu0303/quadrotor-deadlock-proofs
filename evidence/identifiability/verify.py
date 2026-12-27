"""Check the 32 physical restarts and the information limit for 5 mm bias."""

import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import floor, isqrt, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SIGNS = (1, 1, 1, -1, -1, -1)
IDS = range(6)
PAIRS = tuple(combinations(IDS, 2))
ORDERS = tuple(permutations(IDS))
LIMITS = (1500, 2080, 8000)  # millimetres, seconds
TICK = Q(75, 1000)


def millimetres(rows):
    return [(Q(float(x)) * 1000, Q(float(y)) * 1000) for x, y in rows[:, :2]]


def shift(rows, offset):
    return [(x + s * offset, y) for (x, y), s in zip(rows, SIGNS)]


def surviving_orders(lo, hi, orders):
    """Round required transverse separations down in integer micrometres."""
    gap = [[0] * 6 for _ in IDS]
    for i, j in PAIRS:
        span = max(hi[i] - lo[j], hi[j] - lo[i])
        gap[i][j] = gap[j][i] = isqrt(max(0, 270000**2 - span**2))
    live = []
    for order in orders:
        heights = [0] * 6
        for rank, i in enumerate(order):
            heights[i] = max((heights[j] + gap[j][i] for j in order[:rank]), default=0)
            if heights[i] > 700000:
                break
        else:
            live.append(order)
    return live


def certificate(rows, goals, error_mm):
    """Cover each first-exit face using only the supplied positions and error."""
    mid = (max(x for x, _ in rows[:3]) + min(x for x, _ in rows[3:])) / 2
    lo, hi = [], []
    for (x, _), (gx, _), s in zip(rows, goals, SIGNS):
        # Use coordinates relative to the exact midpoint. Enlarge the rear
        # boundary outwards to the next micrometre. The front stays exact.
        rear = floor(1000 * (s * (x - mid) - error_mm))
        assert s * (x - mid) + error_mm < Q(77, 2) < s * (gx - mid) - 80
        left, right = sorted((s * rear, s * 38500))
        assert -1270 <= mid + Q(left, 1000) <= mid + Q(right, 1000) <= 1150
        lo.append(left)
        hi.append(right)
    locks = [(i, j) for i in IDS for j in IDS
             if rows[i][1] + 2 * error_mm < rows[j][1]
             and max(hi[i] - lo[j], hi[j] - lo[i]) < 270000]
    orders = [p for p in ORDERS if all(p.index(i) < p.index(j) for i, j in locks)]
    assert orders
    visits = 0

    def exclude(a, b, candidates):
        nonlocal visits
        visits += 1
        if visits > 2600:
            return False
        live = surviving_orders(a, b, candidates)
        if not live:
            return True
        i = max(IDS, key=lambda k: b[k] - a[k])
        split = (a[i] + b[i]) // 2
        if split == a[i]:
            return False
        lower, upper = a.copy(), b.copy()
        lower[i] = upper[i] = split
        return exclude(a, upper, live) and exclude(lower, b, live)

    for i in IDS:
        a, b = lo.copy(), hi.copy()
        a[i] = b[i] = SIGNS[i] * 38500
        if not exclude(a, b, orders):
            return False
    return True


def separation_sq(a, b):
    """Minimize the pairwise squared distance over the common segment phase."""
    best = None
    for i, j in PAIRS:
        x, y = a[i][0] - a[j][0], a[i][1] - a[j][1]
        u, v = b[i][0] - b[j][0] - x, b[i][1] - b[j][1] - y
        den = u*u + v*v
        t = min(1, max(0, Q(-x*u - y*v, den))) if den else 0
        sq = (x + t*u)**2 + (y + t*v)**2
        best = sq if best is None else min(best, sq)
    return best


def check_walls(x, y, u, v):
    assert max(abs(x), abs(u)) <= 3850
    if min(x, u) >= -1270 and max(x, u) <= 1150:
        assert max(abs(y), abs(v)) <= 350
        return

    def center(z):
        return Q(174, 1000) * min(0, z + 1370) + Q(93, 1000) * max(0, z - 1250)

    points = [(x, y), (u, v)]
    for knot in (-1370, 1250):
        if min(x, u) < knot < max(x, u):
            points.append((knot, y + (v-y) * Q(knot-x, u-x)))
    # The centerline is 0.174-Lipschitz. The vertical gap divided by
    # sqrt(1 + 0.174^2) bounds the distance to either wall from below.
    gap = 450 - max(abs(b - center(a)) for a, b in points)
    assert gap > 0 and gap**2 >= 100**2 * (1 + Q(174, 1000)**2)


def quarter_ticks(a, b):
    length_sq = max((x-u)**2 + (y-v)**2 for (x, y), (u, v) in zip(a, b))
    for n in range(1, 300):
        if all(length_sq <= (2 * bound * (n*TICK)**r)**2
               for r, bound in enumerate(LIMITS, 1)):
            return n
    raise ValueError("Segment exceeds the time search range")


def check_path(points, ticks, start, goals, monotone):
    assert len(points) == len(ticks) + 1 and all(len(q) == 6 for q in points)
    assert points[0] == start
    assert all((x-u)**2 + (y-v)**2 <= 80**2
               for (x, y), (u, v) in zip(points[-1], goals))
    nearest = separation_sq(start, start)
    for a, b, n in zip(points, points[1:], ticks):
        assert type(n) is int and n == quarter_ticks(a, b)
        for i, ((x, y), (u, v)) in enumerate(zip(a, b)):
            assert SIGNS[i] * (u - (x if monotone else start[i][0])) >= 0
            check_walls(x, y, u, v)
        nearest = min(nearest, separation_sq(a, b))
    assert nearest >= 270**2
    return 4 * sum(ticks) * TICK, sqrt(nearest)


def pack(x, order):
    """Reconstruct a transverse arrangement with 0.5 mm of pair reserve."""
    y = [Q(0)] * 6
    for rank, i in enumerate(order):
        for j in order[:rank]:
            sq = Q(541, 2)**2 - (x[i] - x[j])**2
            gap = Q(isqrt(floor(sq * 10**6)) + 1, 1000) if sq > 0 else 0
            y[i] = max(y[i], y[j] + gap)
    spare = (698 - max(y)) / 5
    assert spare >= 0
    return [(x[i], y[i] + spare * order.index(i) - 349) for i in IDS]


def alternative_path(start, goals):
    """Construct the monotone passage independently of the stored waypoints."""
    mid = (max(x for x, _ in start[:3]) + min(x for x, _ in start[3:])) / 2
    first, second = (3, 0, 1, 4, 2, 5), (3, 0, 1, 2, 4, 5)
    x = [mid - s*147 for s in SIGNS]
    points = [start, pack(x, first)]

    def extend(target, order, depth=0):
        if separation_sq(points[-1], target) >= Q(2702, 10)**2:
            points.append(target)
            return
        assert depth < 18
        halfway = [(a[0] + b[0]) / 2 for a, b in zip(points[-1], target)]
        extend(pack(halfway, order), order, depth + 1)
        extend(target, order, depth + 1)

    x[1] = x[5] = mid
    extend(pack(x, first), first)
    points.append(pack(x, second))
    x[1], x[5] = mid + 147, mid - 147
    extend(pack(x, second), second)
    x[1], x[5] = Q(950), Q(-950)
    extend(pack(x, second), second)
    for i, j, low, high in [(0, 4, 60, 590), (2, 3, 250, 250)]:
        y = [-335, 0, low, -low, 335, 0]
        points.append(list(zip(x, y)))
        x[i], x[j] = Q(high), Q(-high)
        points.append(list(zip(x, y)))
    for xs in (x, [1100]*3 + [-1100]*3, [1250]*3 + [-1370]*3):
        points.append(list(zip(xs, [-290, 0, 290]*2)))
    return points + [goals]


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    archive = ROOT / "snapshots.npz"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
        "e6f88091941fb5be310ed852fd10a09f02541ec26c0ac60f08ccbf42268e7d75")
    data = (ROOT / "passages.json").read_bytes().strip()
    assert hashlib.sha256(data).hexdigest() == (
        "9f5c8dd1050f0d7bc8066a5eb624727768ab568ae807ce440e974a769ad22d6c")
    passages = json.loads(data)
    counts = Counter()
    drift = Q(0)
    print("case required alarm passage     seconds min_pair_mm")
    with np.load(archive, allow_pickle=False) as panel:
        assert len(set(panel["names"])) == 32
        for k, name in enumerate(panel["names"]):
            reading, stored, goals = [millimetres(panel[key][k]) for key in ("z", "p", "goals")]
            actual, alt = shift(reading, 5), shift(reading, -5)
            assert shift(actual, -5) == shift(alt, 5) == reading
            delta = [(x-u, y-v) for (x, y), (u, v) in zip(actual, stored)]
            drift = max(drift, *(abs(v) for row in delta for v in row))
            assert drift < Q(1, 10**10)
            for start in (actual, stored):
                assert separation_sq(start, start) >= 270**2
                for x, y in start:
                    check_walls(x, y, x, y)

            alarm = certificate(reading, goals, 5)
            required = certificate(actual, goals, 0)
            assert required == certificate(stored, goals, 0)
            counts[required, alarm] += 1
            assert not alarm or required
            if alarm:
                print(f"{name}  {int(required):8d} {int(alarm):5d} -")
                continue
            record = passages.pop(name)
            points = [[(Q(x), Q(y)) for x, y in row] for row in record["points_mm"]]
            ticks = record["phase_ticks"]
            if required:
                assert record["world"] == "alternative"
                generated = alternative_path(alt, goals)
                assert generated == points and generated[-1] == goals
                duration, dist = check_path(generated, ticks, alt, goals, True)
                assert len(ticks) == 17 and duration == Q(201, 10)
            else:
                assert record["world"] == "actual"
                check_path(points, ticks, stored, goals, False)
                moved = [[(x+dx, y+dy) for (x, y), (dx, dy) in zip(q, delta)] for q in points]
                duration, dist = check_path(moved, ticks, actual, goals, False)
            print(f"{name}  {int(required):8d} {int(alarm):5d} {record['world']:11s} "
                  f"{float(duration):7.1f} {dist:11.6f}")
    assert not passages
    assert counts == {(True, True): 8, (True, False): 8, (False, False): 16}
    missed = counts[True, False]
    hits = counts[True, True]
    positives = hits + missed
    print(f"Required retreat: {positives}/32. Certified: {hits}/{positives}. "
          f"False alerts: {counts[False, True]}/{counts[False, False]}.")
    print(f"Same-reading passages: {missed}. Sound detection ceiling: "
          f"{positives - missed}/{positives}. Max input drift: {float(drift):.3g} mm.")


if __name__ == "__main__":
    run()
