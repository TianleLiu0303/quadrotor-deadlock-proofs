"""Lower bound on maximum axial retreat of any successful *reference*.

Only measured x, y positions and task goals enter. Units on input are m.
Fixed-altitude opposing triples, eastbound then westbound, in a surveyed
uniform neck with center space |y| <= width/2 on |x| <= 1.1 m.
All output distances are in micrometres. Zero denotes abstention.
"""

from pathlib import Path
import ctypes as C
from fractions import Fraction as Q
from itertools import combinations
from math import floor, ceil, isqrt

N = range(6)
EDGES = tuple(combinations(N, 2))
SHUFFLES = tuple(
    tuple((sum(t < k for t in p) if k in p else 3 + k - sum(t < k for t in p)) for k in N)
    for p in combinations(N, 3)
)


def _um(a):
    return Q(float(a)) * 1000000


def _admissible(L, H, d, w, orders):
    edges = [[0] * 6 for _ in N]
    for i, j in EDGES:
        dx = max(H[i] - L[j], H[j] - L[i])
        if dx < d:
            edges[i][j] = edges[j][i] = isqrt(d * d - dx * dx)
    live = []
    for a, b, c, e, f, g in orders:
        # Longest path in the transverse order, all differences nonnegative.
        u = edges[a][b]
        v = max(edges[a][c], u + edges[b][c])
        t = max(edges[a][e], u + edges[b][e], v + edges[c][e])
        if t > w:
            continue
        r = max(edges[a][f], u + edges[b][f], v + edges[c][f], t + edges[e][f])
        if r > w:
            continue
        if max(edges[a][g], u + edges[b][g], v + edges[c][g], t + edges[e][g], r + edges[f][g]) <= w:
            live.append((a, b, c, e, f, g))
    return live


def _strict(z, goals, d=285000, width=685000, limit=360):
    """Returns a certified integer lower bound, not a retreat command.

    Inputs d, width are integers in micrometres. Reserve 5 mm position bias
    and optionally 2.5 mm tracking per aircraft. A proof for a reference
    with these margins alone cannot establish physical deadlock.
    """
    result = dict(um=0, pair=[], kind="abstain", visits=0, cut=None)
    if len(z) != 6 or len(goals) != 6 or not (0 < d <= width <= 700000):
        return result
    if not all((1 if i < 3 else -1) * float(goals[i][0]) >= 1.2 for i in N):
        return result
    d, width = int(d), int(width)
    x, y = ([_um(row[k]) for row in z] for k in range(2))
    a = sorted(range(3), key=lambda i: y[i])
    b = sorted(range(3, 6), key=lambda i: y[i])
    i, j = a[1], b[1]
    gap = x[j] - x[i]
    if not 0 < gap < d:
        return result
    if not all(2 * abs(v) <= width for v in y):
        return result
    if not all((x[k] - x[other]) ** 2 + (y[k] - y[other]) ** 2 >= d * d for k, other in EDGES):
        return result
    center = round((max(x[:3]) + min(x[3:])) / 2)
    r = (d - gap) / 2
    rank = a + b
    locks = [
        (k, other) if y[k] < y[other] else (other, k)
        for k in a
        for other in b
        if x[other] - x[k] + 2 * r <= d
    ]
    # If the excursion is strictly below r then these opposite ranks
    # cannot exchange transversely, even when gap + 2r = d.
    orders = [tuple(rank[n] for n in s) for s in SHUFFLES]
    orders = [o for o in orders if all(o.index(k) < o.index(other) for k, other in locks)]
    if not orders:
        return result

    def cover(L, H, orders, n=0):
        if result["visits"] >= limit or n > 60:
            return False
        result["visits"] += 1
        live = _admissible(L, H, d, width, orders)
        if not live:
            return True
        t = max(N, key=lambda m: H[m] - L[m])
        mid = (H[t] + L[t]) // 2
        if mid <= L[t]:
            return False
        left, right = H.copy(), L.copy()
        left[t] = right[t] = mid
        return cover(L, left, live, n + 1) and cover(right, H, live, n + 1)

    for cut in (38500, 24000, 12000, 0, -15000):
        lo = [floor(x[m]) - ceil(r) if m < 3 else center - cut for m in N]
        hi = [ceil(x[m]) + ceil(r) if m >= 3 else center + cut for m in N]
        if not all(-1100000 < lo[m] < x[m] < hi[m] < 1100000 for m in N):
            continue
        if 2 * cut >= d:
            continue
        if not all(hi[k] - lo[other] < d for side in (a, b) for k in side for other in side):
            continue
        if not all(y[k] != y[other] for k, other in locks):
            continue
        for face in N:
            L, H = lo.copy(), hi.copy()
            if face < 3:
                L[face] = H[face]
            else:
                H[face] = L[face]
            if not cover(L, H, orders):
                break
        else:
            result.update(
                um=floor(r), pair=[i, j], kind="middle", cut=cut, exact_um=str(r), orders=len(orders)
            )
            return result
    return result


# The C++ and Python implementations use identical partitions in progress
# coordinates, positive for each aircraft independent of flight direction.


def _native():
    import os

    lib = Path(os.environ["CERTDAR_NATIVE"]) / "box_native.so"
    if not lib.is_file():
        raise FileNotFoundError(lib)
    fn = C.CDLL(str(lib)).test_progress_box
    fn.argtypes = [
        C.POINTER(C.c_int),
        C.POINTER(C.c_int),
        C.c_int,
        C.POINTER(C.c_int),
        C.POINTER(C.c_int),
    ]
    fn.restype = None
    return fn


_NATIVE = _native()
_SIGN = (1, 1, 1, -1, -1, -1)
_Vec = C.c_int * 6
_DEPTH = 56


def _fill(x, y, d, width, r, offsets, limit):
    # Outward rounding at the retreat faces. The forward faces can be
    # arbitrary as long as all are strictly between starts and goals.
    c = round((max(x[:3]) + min(x[3:])) / 2)
    order = sorted(N, key=lambda i: (i // 3, -_SIGN[i] * x[i]))
    rear = [s * (floor(s * v) - r) for s, v in zip(_SIGN, x)]
    T = [c + _SIGN[i] * offsets[order.index(i) % 3] for i in N]
    caps = [s * (t - o) for s, t, o in zip(_SIGN, T, rear)]
    if min(caps) <= r or any(abs(v) >= 1100000 for v in T + rear):
        return False, 0
    lo = [min(t, o) for t, o in zip(T, rear)]
    hi = [max(t, o) for t, o in zip(T, rear)]
    if any(hi[i] - lo[j] >= d for i in N for j in N if i // 3 == j // 3):
        return False, 0
    if _NATIVE:
        a = [*rear, *rear, *_SIGN, d, width, 0, *([0] * 36), *[int(y[i] < y[j]) for i in N for j in N]]
        counts = _Vec()
        budget = C.c_int(limit)
        _NATIVE((C.c_int * len(a))(*a), _Vec(*caps), _DEPTH, C.byref(budget), counts)
        return all(v > 0 for v in counts), limit - budget.value
    rank = sorted(N, key=lambda i: (i // 3, y[i]))
    locks = [
        (i, j)
        for i in N
        for j in N
        if i // 3 != j // 3 and y[i] < y[j] and max(hi[i] - lo[j], hi[j] - lo[i]) < d
    ]
    orders = [tuple(rank[n] for n in s) for s in SHUFFLES]
    orders = [o for o in orders if all(o.index(k) < o.index(other) for k, other in locks)]
    visits = 0

    def cover(L, H, orders, n):
        nonlocal visits
        if visits >= limit:
            return False
        visits += 1
        live = _admissible(L, H, d, width, orders)
        if not live:
            return True
        if not n:
            return False
        j = max(N, key=lambda m: H[m] - L[m])
        half = (H[j] - L[j]) // 2
        if half == 0:
            return False
        if n == _DEPTH:
            for p in [L[:3] + H[3:], H[:3] + L[3:]]:
                if _admissible(p, p, d, width, live):
                    return False
        A, B = L.copy(), H.copy()
        A[j] = B[j] = L[j] + half if j < 3 else H[j] - half
        if j < 3:
            return cover(L, B, live, n - 1) and cover(A, H, live, n - 1)
        return cover(A, H, live, n - 1) and cover(L, B, live, n - 1)

    ok = True
    for face in N:
        L, H = lo.copy(), hi.copy()
        L[face] = H[face] = T[face]
        if not cover(L, H, orders, _DEPTH):
            ok = False
        if visits >= limit:
            break
    return ok and face == 5, visits


def proof(z, goals, d=285000, width=685000, limit=360):
    """Measured positions only. Return an integer lower bound in micrometres.

    pair identifies the transverse middle ranks. A mixed-order certificate
    does not force either middle aircraft in particular to retreat.
    """
    if type(d) is not int or type(width) is not int:
        raise TypeError("integer micrometres expected")
    result = _strict(z, goals, d, width, limit)
    if not result["um"] or d < 285000:
        return result
    x, y = ([_um(row[k]) for row in z] for k in range(2))
    best = result["um"]
    # Start close to a passing depth. Search additional caps by bisection.
    cuts = (24000, 0, 0)
    lo, hi = best, 25000
    for trial in range(8):
        if hi - lo < 80:
            break
        r = (lo + hi) // 2
        ok, n = _fill(x, y, d, width, r, cuts, 8500)
        result["visits"] += n
        if ok:
            lo = r
            result.update(um=r, kind="mixed", cut=list(cuts), exact_um=str(r), orders=20)
        else:
            # Failed proof does not give a feasible upper bound.
            hi = r
    return result
