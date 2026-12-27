"""Recompute Table III from two orders of flight records and archived controls."""

import csv
from hashlib import sha256
from pathlib import Path
from statistics import fmean

import numpy as np

if __package__:
    from .geometry import SIGNS, certify, scan_alert, upper_bound
else:
    from geometry import SIGNS, certify, scan_alert, upper_bound

HERE = Path(__file__).resolve().parent
CASES = [f"S{i:02d}_{side}" for i in range(1, 25) for side in "AB"]
METHODS = ("Plain", "Scan", "Prune", "Guide")
GRID = [6000, 12000, 24000, 48000]
SIGN = np.array(SIGNS)
STEP = .075
EXPECTED = {
    "Plain": "27 8.67 3.40 3.161 7.525 8.008 22.460",
    "Scan":  "27 8.60 3.40 3.098 7.461 7.842 22.459",
    "Prune": "39 8.53 3.40 3.032 7.395 7.538 22.458",
    "Guide": "39 8.42 3.29 3.031 7.395 7.538 22.461",
}


def schedule(method, alert, lower):
    if method == "Scan" and alert:
        return GRID + [0]
    if method in ("Plain", "Scan"):
        return [0] + GRID
    caps = {0, *GRID}
    if method == "Guide":
        caps.update(c + lower for c in GRID)
    return sorted(c for c in caps if c >= lower)


def check_hulls(p, v, a, jerk):
    """Numerical continuous checks on each cubic via its Bernstein controls."""
    norm = lambda u: np.linalg.norm(u, axis=-1)
    tol = 1e-9
    assert max(norm(v).max(), norm(v[:-1] + STEP*a[:-1]/2).max()) <= 1.5 + tol
    assert norm(a).max() <= 2.08 + tol and norm(jerk).max() <= 8 + tol
    hull = np.stack([p[:-1], p[:-1]+v[:-1]*STEP/3, p[1:]-v[1:]*STEP/3, p[1:]], axis=2)
    i, j = np.triu_indices(6, 1)
    rel = hull[:, i] - hull[:, j]
    axis = rel.mean(axis=2, keepdims=True)
    assert norm(axis).min() > 0
    assert np.all((axis * rel).sum(axis=-1) >= (.285 - tol) * norm(axis))
    # Rotate westbound coordinates by pi. Each route enters a right-rising arm.
    x, y = np.moveaxis(hull * SIGN[None, :, None, None], -1, 0)
    bend = np.where(SIGN > 0, 1.25, 1.37)[:, None]
    slope = np.where(SIGN > 0, .093, .174)[:, None]
    residual = y - slope * (x - bend)
    limit = .45 - .1075 * np.hypot(1, slope) + tol
    assert x.min() >= -1.06 and x.max() <= 3.8425 + tol
    assert y.min() >= -.3425 - tol and (residual >= -limit).all()
    assert ((y <= .3425 + tol).all(axis=2) | (residual <= limit).all(axis=2)).all()


def reference(park, z, goal, jerk, cp, cap):
    """Integrate the eight-step link and spline, then find the cubic extrema."""
    n = 16 if 19000 <= cap <= 24500 else 15
    assert cp.shape == (6, n+3, 2) and jerk.shape == (8+4*n, 6, 3)
    assert np.max(abs(jerk[:, :, 2])) < 1e-12
    u = jerk[:, :, :2]
    expected = np.repeat(np.diff(cp, n=3, axis=1) / .3**3, 4, axis=1)
    assert abs(expected - u[8:].transpose(1, 0, 2)).max() < 1e-8
    assert abs(cp[:, 0] - z).max() < 1e-8
    assert ((z[:, 0, None]-cp[:, :, 0])*SIGN[:, None]).max() <= cap*1e-6 + 1e-8
    if cap == 0:
        assert (np.diff(cp[:, :, 0], axis=1)*SIGN[:, None]).min() >= -1e-8
    p, v, a = np.zeros((3, len(u)+1, 6, 2))
    p[0] = park
    h = STEP
    for k, j in enumerate(u):
        p[k+1] = p[k] + h*(v[k] + h*(a[k]/2 + h*j/6))
        v[k+1] = v[k] + h*(a[k] + h*j/2)
        a[k+1] = a[k] + h*j
    assert abs(p[8] - z).max() < 1e-8
    assert max(abs(t[k]).max() for t in (v, a) for k in (8, -1)) < 1e-7
    assert np.linalg.norm(p[-1]-goal, axis=1).max() <= .0725
    check_hulls(p, v, a, u)
    # The reference origin is the measured stop after the link. Evaluate
    # both endpoints and all interior real roots of the axial velocity.
    peak = ((p[8, :, 0] - p[8:, :, 0])*SIGN).max()
    for k in range(8, len(u)):
        for i, sign in enumerate(SIGNS):
            speed, acc, j = v[k, i, 0], a[k, i, 0], u[k, i, 0]
            for root in np.roots([j/2, acc, speed]):
                if root.imag == 0 and 0 < root.real < h:
                    t = root.real
                    x = p[k, i, 0] + t*(speed + t*(acc/2 + t*j/6))
                    peak = max(peak, sign * (p[8, i, 0] - x))
    return peak * 1000


def check_flight(row):
    """Apply finish thresholds to recorded scalar scores from both meshes."""
    def number(key):
        return float(row[key])
    assert 0 < int(row["ticks"])*STEP <= 8.5
    assert 0 < number("exchange_s") < number("arrival_s") < 120
    assert 0 < number("fine_arrival_s") < 120
    assert number("pair_m") >= .27 and number("wall_m") >= .10
    assert number("track_mm") <= 2.5
    assert number("speed_m_s") <= 1.50 and number("accel_m_s2") <= 2.08
    return max(number(f"d{i}_mm") for i in range(1, 7))


def collect(data, rows):
    observed = {(r["case"], r["method"], int(r["rep"])): r for r in rows}
    assert len(observed) == len(rows) == 384
    assert data["inputs"].shape == (48, 4, 6, 2) and data["lambda_um"].shape == (48,)
    truth, lower, upper, results = {}, {}, {}, {}
    cache = {}
    for idx, (case, inputs) in enumerate(zip(CASES, data["inputs"])):
        x, z, park, goal = inputs
        bound = int(data["lambda_um"][idx])
        truth[case] = certify(x, goal)
        lower[case] = certify(z, goal, bound)
        if truth[case] > 0:
            upper[case] = upper_bound(z, goal, data[case+"_witness"])
            assert lower[case] <= upper[case] <= lower[case] + 2.43
        alert = scan_alert(z)
        order = [[r["method"] for r in rows if r["case"] == case and int(r["rep"]) == rep]
                 for rep in (0, 1)]
        assert order[0] == order[1][::-1]
        shared = set()
        for method in METHODS:
            pair = [observed[case, method, rep] for rep in (0, 1)]
            for k in ("jerk_sha256", "spline_sha256", "caps_um", "rounds"):
                assert pair[0][k] == pair[1][k], (case, method, k)
            row = pair[0]
            caps = list(map(int, row["caps_um"].split("/")))
            assert caps == schedule(method, alert, bound)[:len(caps)]
            assert int(row["rounds"]) == 4 * len(caps)
            h, c = row["jerk_sha256"], row["spline_sha256"]
            if method != "Guide":
                shared.add((h, c))
            key = case, h, c, caps[-1]
            if key not in cache:
                jerk, cp = data["jerk_"+h], data["cp_"+c]
                assert sha256(jerk.tobytes()).hexdigest() == h
                assert sha256(cp.tobytes()).hexdigest() == c
                cache[key] = reference(park, z, goal, jerk, cp, caps[-1])
            ref = cache[key]
            assert bound/1000 - 1e-4 <= ref <= caps[-1]/1000 + 1e-4
            result = {k: fmean(float(r[k]) for r in pair)
                      for k in ("exchange_s", "arrival_s", "length_m", "rounds")}
            result.update(first=int(len(caps) == 1), peak=fmean(map(check_flight, pair)),
                          ref=ref, gap=ref-bound/1000)
            results[case, method] = result
        assert len(shared) == 1, f"plain, scan and prune disagree on {case}"
    assert len(upper) == len({n[:3] for n in upper}) == 12
    assert sum(v > 0 for v in lower.values()) == 15
    print(f"{len(rows)} recorded finishes passed. {len(cache)} distinct plans checked.")
    print("Plain, Scan and Prune match on 48/48 starts in both orders.")
    print(f"12 physical obstructions, {min(truth[n] for n in upper):.3f} to "
          f"{max(truth.values()):.3f} mm. 15 positive reference bounds verified.")
    return results, upper, lower


def report(results, upper, lower):
    def avg(method, field, subset=CASES):
        return fmean(results[n, method][field] for n in subset)
    print("\nMethod First D_mm DeltaD_mm Tex_s T_s T12_s L_m")
    for method in METHODS:
        first = sum(results[n, method]["first"] for n in CASES)
        values = (f"{first} {avg(method, 'peak'):.2f} {avg(method, 'gap'):.2f} "
                  f"{avg(method, 'exchange_s'):.3f} {avg(method, 'arrival_s'):.3f} "
                  f"{avg(method, 'arrival_s', upper):.3f} {avg(method, 'length_m'):.3f}")
        print(f"{method:<6} {values}")
        assert values == EXPECTED[method], method
    print("\nMean rounds on the 12 physical obstructions")
    for method, count in zip(METHODS, (16, 12, 4, 4)):
        assert all(results[n, method]["rounds"] == count for n in upper)
        print(f"{method:<6} {avg(method, 'rounds', upper):g}")
    for subset, base, expected in [(upper, "Plain", "0.470"), (upper, "Scan", "0.304"),
                                   (CASES, "Scan", "0.066")]:
        delta = [results[n, base]["arrival_s"] - results[n, "Prune"]["arrival_s"] for n in subset]
        gain = f"{fmean(delta):.3f}"
        assert gain == expected
        print(f"Prune saves {gain} s vs {base} on {len(delta)} starts, "
              f"earlier on {sum(d > 0 for d in delta)}/{len(delta)}.")
    lo = fmean(max(0, results[n, "Prune"]["ref"]-upper[n]) for n in upper)
    hi = avg("Prune", "gap", upper)
    assert (f"{lo:.2f}", f"{hi:.2f}") == ("2.45", "4.64")
    print(f"Mean Prune reference optimality gap on 12 starts in [{lo:.2f}, {hi:.2f}] mm.")
    print(f"Largest witness interval {max(upper[n]-lower[n] for n in upper):.3f} mm.")
    reduced = [n for n in CASES if results[n, "Prune"]["ref"]-results[n, "Guide"]["ref"] > .01]
    assert len(reduced) == 2 and set(reduced).isdisjoint(upper)
    print("Guide reduces reference retreat by over 0.01 mm on " + ", ".join(reduced) + ".")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    csv_file, archive = HERE/"runs.csv", HERE/"plans.npz"
    assert sha256(csv_file.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == (
        "0984063969fc22a97d078604667cd1ce0a84808ac89821847985a617367c0ca9")
    assert sha256(archive.read_bytes()).hexdigest() == (
        "a275b1a4094c4bed618d8ad2c4fec4b59ea6ea96fff0caa062fec4bd500991e9")
    with csv_file.open(newline="", encoding="ascii") as f, np.load(archive, allow_pickle=False) as data:
        report(*collect(data, list(csv.DictReader(f))))
