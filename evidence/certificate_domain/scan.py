"""Classify six-aircraft snapshots with the exchange and packing theorems.

Run python scan.py to reproduce the CSV. Run python scan.py --plot figure.pdf
to also render the figure (Matplotlib). Geometry and strict tests use integers.
"""
import argparse
import csv
import itertools
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
D = 2000                    # coordinate units per d
CAP = 200                   # 0.10 d
GAP = 2200                  # 1.10 d
TRAVEL = 7200               # 3.60 d
MARGIN = 60                 # 0.03 d
GRID = 50                   # 0.025 d
COARSE = 20                 # 0.010 d
FINE = 10                   # 0.005 d
RANKS = range(3)


def separated(points):
    return all((x1 - x2)**2 + (y1 - y2)**2 >= D**2
               for (x1, y1), (x2, y2) in itertools.combinations(points, 2))


def first_trial(width, minimum_gap, maximum_gap, initial_spread, k, step, cap=CAP):
    """Smallest positive grid h satisfying every packing premise."""
    n = k - 1
    # All six goals require exactly TRAVEL axial advance. S<d is strict.
    stop = min(minimum_gap // 2, D - cap - initial_spread - 1, TRAVEL - 1)
    for h in range(step, stop + 1, step):
        spread = initial_spread + cap + h
        beta_sq = D**2 - spread**2
        # Equivalent to (G+delta-h)^2 + (W-n*sqrt(beta_sq))^2 < d^2.
        lhs = (maximum_gap + cap - h)**2 + width**2 + n**2 * beta_sq - D**2
        if lhs < 0 or lhs**2 < 4 * width**2 * n**2 * beta_sq:
            return h
    return None


def classify(width, xs, step):
    # Rank order is strict by construction. Every opposing pair must exchange
    # order at its pair of goals. The strip has the same span at every section.
    if width < D:
        return "pair", 0
    for k, label in ((2, "four"), (3, "six_only")):
        trials = []
        for front in itertools.combinations(RANKS, k):
            for back in itertools.combinations(RANKS, k):
                f = [xs[0][i] for i in front]
                r = [xs[1][i] for i in back]
                gaps = [right - left for left, right in zip(f, r)]
                span = max(max(f) - min(f), max(r) - min(r))
                h = first_trial(width, min(gaps), max(gaps), span, k, step)
                if h is not None:
                    trials.append(h)
        if trials:
            return label, min(trials)
    return "unresolved", None


def normalized(length):
    return "" if length is None else f"{length / D:.3f}"


def scan():
    rows = []
    for width in range(2200, 5801, GRID):
        transverse = (MARGIN, width // 2, width - MARGIN)
        for offset in range(0, 2201, GRID):
            xs = ((0, -offset, 0), (GAP, GAP + offset, GAP))
            starts = [point for group in xs for point in zip(group, transverse)]
            goals = [(x + sign * TRAVEL, y)
                     for sign, group in zip((1, -1), xs) for x, y in zip(group, transverse)]
            assert min(x for x, _ in goals[:3]) > max(x for x, _ in goals[3:])
            valid = separated(starts) and separated(goals)
            if valid:
                category, trial = classify(width, xs, COARSE)
                fine_category, fine_trial = classify(width, xs, FINE)
            else:
                category = fine_category = "invalid"
                trial = fine_trial = None
            auxiliary_h = None
            if category == "unresolved" and width // 2 - MARGIN >= D:
                # Center both reference columns on their outer aircraft. The
                # actual middle ranks start at signed progress -offset and
                # obey signed progress >= -offset-CAP for all admissible time.
                # Their terminal signed progress is TRAVEL-offset.
                assert TRAVEL - offset > GAP // 2
                auxiliary_h = first_trial(width, GAP, GAP, 0, 3, COARSE, cap=CAP + offset)
            rows.append(dict(width_d=normalized(width), offset_d=normalized(offset),
                             category=category, witness_h_d=normalized(trial),
                             fine_category=fine_category, fine_h_d=normalized(fine_trial),
                             shifted_reference_h_d=normalized(auxiliary_h)))
    return rows


def plot(rows, destination):
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch
    import numpy as np

    widths = sorted({float(row["width_d"]) for row in rows})
    offsets = sorted({float(row["offset_d"]) for row in rows})
    keys = ["four", "six_only", "unresolved", "invalid"]
    colors = ["#307AA8", "#E9954C", "#E2E9E9", "#FAFAFA"]
    data = np.array([keys.index(row["category"]) for row in rows]).reshape(len(widths), len(offsets)).T
    cmap = ListedColormap(colors)
    grid = GRID / D
    left, right = widths[0] - grid/2, widths[-1] + grid/2
    bottom, top = offsets[0] - grid/2, offsets[-1] + grid/2
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
                         "font.size": 7.5, "mathtext.fontset": "stix", "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(3.38, 1.87))
    fig.subplots_adjust(left=.145, right=.975, bottom=.236, top=.81)
    ax.imshow(data, origin="lower", interpolation="nearest", aspect="auto", cmap=cmap,
              norm=BoundaryNorm(np.arange(-.5, 4.5), 4), extent=(left, right, bottom, top))
    x, y = np.meshgrid(widths, offsets)
    ax.contour(x, y, data == 3, levels=[.5], colors=["#787878"], linewidths=.55)
    ax.plot(2.10, 0, marker="*", markersize=4.2, color="black", clip_on=False, zorder=5)
    ax.set(xlabel=r"Width available to centers  $W/d$", ylabel=r"Axial offset  $a/d$",
           xticks=[1.1, 1.4, 1.7, 2.0, 2.3, 2.6, 2.9], yticks=[0, .25, .50, .75, 1.0])
    ax.tick_params(length=2.2, pad=1.5)
    for spine in ax.spines.values():
        spine.set(linewidth=.6, color="#38434A")
    inset = ax.inset_axes([.60, .42, .35, .43])
    inset.imshow(data, origin="lower", interpolation="nearest", aspect="auto", cmap=cmap,
                 norm=BoundaryNorm(np.arange(-.5, 4.5), 4), extent=(left, right, bottom, top))
    inset.plot(2.10, 0, marker="*", markersize=4, color="black")
    auxiliary = [row for row in rows if row["shifted_reference_h_d"]]
    inset.scatter([float(row["width_d"]) for row in auxiliary],
                  [float(row["offset_d"]) for row in auxiliary],
                  s=7, facecolors="none", edgecolors="#252525", linewidths=.55)
    inset.set(xlim=(2.04, 2.36), ylim=(-.012, .095), xticks=[2.1, 2.3], yticks=[0, .05])
    inset.tick_params(length=1.4, pad=1.2, labelsize=6.2)
    for spine in inset.spines.values():
        spine.set(linewidth=.5, color="#6b7478")
    ax.indicate_inset_zoom(inset, edgecolor="#657074", linewidth=.5, alpha=.8)
    legend = [Patch(facecolor=color, edgecolor="#78838A", linewidth=.4, label=label)
              for color, label in zip(colors, ["Four suffice", "Six only", "Unresolved", "Infeasible starts"])]
    ax.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5, 1.02), frameon=False,
              ncol=2, handlelength=.9, handleheight=.75, columnspacing=1.0, borderaxespad=0,
              handletextpad=.35, labelspacing=.15)
    fig.savefig(destination, dpi=330)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "results.csv")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    rows = scan()
    with args.out.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(dict(Counter(row["category"] for row in rows)))
    print("Changed classifications at half h spacing:",
          sum(row["fine_category"] != row["category"] for row in rows))
    print("Unresolved snapshots independently certified with aligned reference columns:",
          sum(bool(row["shifted_reference_h_d"]) for row in rows))
    if args.plot:
        plot(rows, args.plot)


if __name__ == "__main__":
    main()
