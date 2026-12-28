"""Plot one verified five-aircraft path and the six-aircraft obstruction of Fig. 2."""

import argparse
import importlib.util
from math import sqrt
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle


FIGURES = Path(__file__).resolve().parent
FORWARD, REVERSE = "#225d88", "#ae511a"
INK, RULE = "#23323a", "#7f8a90"
DISTANCE, FILL = "#983c40", "#d9e8ed"
RANK_STYLES = ("-", "--", ":")


def load_witness(checker_path):
    spec = importlib.util.spec_from_file_location("six_vs_four", checker_path)
    source = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(source)
    return source


def initial_positions(ax, source, agents):
    """True initial positions in the common strip of admissible centers."""
    width = float(source.WIDTH)
    ax.set(xlim=(-1.7, 2.8), ylim=(-.24, width + .24), aspect="equal")
    ax.axis("off")
    for y in (0, width):
        ax.plot((-1.55, 2.65), (y, y), color=RULE, linewidth=.65)
    if (0, 0) not in agents:
        vacancy = (float(source.STARTS[0]), float(source.LANES[0]))
        ax.add_patch(Circle(vacancy, radius=.145, edgecolor="#717f86",
                            facecolor="white", linewidth=.8,
                            linestyle=(0, (1.5, 1.05)), clip_on=False, zorder=4))
        ax.annotate(r"$F_1$ removed", vacancy, xytext=(-5, 4.2),
                    textcoords="offset points", va="center", ha="right",
                    color="#495860", fontsize=6.9, zorder=5)
    for direction, rank in agents:
        x = float(source.STARTS[direction])
        y = float(source.LANES[rank])
        sign = 1 if direction == 0 else -1
        color = FORWARD if direction == 0 else REVERSE
        ax.scatter(x, y, marker=">" if direction == 0 else "<", s=17,
                   facecolor=color, edgecolor="white", linewidth=.35, zorder=3)
        name = "F" if direction == 0 else "R"
        vertical_offset = (3.4, 0, -3.4)[rank]
        ax.annotate("$" + name + "_{" + str(rank + 1) + "}$", (x, y),
                    xytext=(-4 * sign, vertical_offset),
                    textcoords="offset points", va="center",
                    ha="right" if direction == 0 else "left", color=color, fontsize=7.4)


def path_projection(ax, source):
    """Sample the exact rest-to-rest time law within each construction phase."""
    subset = source.FLEET[1:]
    states = source.five_path(subset)
    source.verify_path(subset, states)
    x = np.asarray(states, dtype=float)[:, :, 0]
    phase = np.linspace(0, len(x)-1, 89*(len(x)-1)+1)
    j = np.minimum(phase.astype(int), len(x)-2)
    positions = x[j] + source.progress(phase-j)[:, None] * (x[j+1] - x[j])
    for xseries, (direction, rank) in zip(positions.T, subset):
        color = FORWARD if direction == 0 else REVERSE
        ax.plot(phase, xseries, color=color, linestyle=RANK_STYLES[rank],
                linewidth=1.15, dash_capstyle="butt")
    ax.set(xlim=(0, len(states)-1), ylim=(-3, 4.1), xticks=(0, 3, 6, 9), yticks=(-2, 0, 2, 4),
           xlabel="Construction phase", ylabel=r"Axial position  $x/d$")


def separation_envelope(ax, source):
    """Necessary component bounds for a same-rank pair at a first advance."""
    delta, h = float(source.ALLOWANCE), float(source.ADVANCE)
    start_gap = float(source.STARTS[1] - source.STARTS[0])
    beta = sqrt(1 - (h + delta)**2)
    xmin = start_gap - 2*h
    xmax = start_gap + delta - h
    ymax = float(source.WIDTH) - 2*beta
    gap_squared = xmax**2 + ymax**2
    assert 0 < xmin <= xmax and ymax > 0 and 0.908 < gap_squared < 0.910

    y = np.linspace(0, .85, 200)
    ax.plot(np.sqrt(1 - y**2), y, color=DISTANCE, lw=1.3)
    ax.add_patch(Rectangle((xmin, 0), xmax - xmin, ymax, facecolor=FILL,
                           edgecolor=FORWARD, linewidth=.9))
    ax.plot(xmax, ymax, "o", color=FORWARD, markersize=2.7)
    ax.annotate(rf"$\approx {sqrt(gap_squared):.3f}d$", xy=(xmax, ymax), xytext=(.58, .42),
                ha="center", va="bottom", color=FORWARD,
                arrowprops={"arrowstyle": "-", "lw": .6, "color": FORWARD, "shrinkB": 1})
    ax.text(.82, .71, r"$d$", color=DISTANCE, fontsize=8.5)
    ax.set(xlim=(.40, 1.055), ylim=(0, .83), xticks=(.54, .92), yticks=(0, .25, .50, .75),
           xticklabels=(".54", ".92"), yticklabels=("0", ".25", ".50", ".75"),
           xlabel=r"Axial gap  $\Delta x/d$", ylabel=r"Lateral gap  $|\Delta y|/d$")
    ax.set_aspect("equal", adjustable="box")


def render(checker_path, destination, preview):
    source = load_witness(checker_path)
    mpl.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 7.4, "mathtext.fontset": "stix", "pdf.fonttype": 42,
        "axes.labelcolor": INK, "axes.edgecolor": RULE, "axes.linewidth": .6,
        "text.color": INK, "xtick.color": INK, "ytick.color": INK,
        "xtick.labelsize": 6.9, "ytick.labelsize": 6.9,
    })
    fig = plt.figure(figsize=(3.42, 2.43))
    for x, label in ((.04, "(a) Five can pass"), (.54, "(b) Six require retreat")):
        fig.text(x, .974, label, va="top", fontweight="bold", fontsize=8.0)
    initial_positions(fig.add_axes([.052, .64, .40, .27]), source, source.FLEET[1:])
    initial_positions(fig.add_axes([.552, .64, .40, .27]), source, source.FLEET)
    left = fig.add_axes([.135, .16, .345, .410])
    right = fig.add_axes([.640, .16, .305, .410])
    path_projection(left, source)
    separation_envelope(right, source)
    legend_ax = fig.add_axes([.043, .590, .454, .050])
    legend_ax.set(xlim=(0, 1), ylim=(0, 1))
    legend_ax.axis("off")
    legend_ax.text(.01, .54, "Rank", va="center", fontsize=6.8)
    for rank, style in enumerate(RANK_STYLES):
        x = .24 + .25 * rank
        legend_ax.plot([x, x + .10], [.54, .54], ls=style, color=INK, lw=.9)
        legend_ax.text(x + .12, .54, str(rank+1), va="center", fontsize=6.8)
    fig.text(.74, .616, r"$\delta=0.10d,\;\;h=0.28d$", ha="center", va="center", fontsize=7.1)
    for a in (left, right):
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(length=2.2, pad=1.8, width=.55, direction="out")
        a.xaxis.labelpad = 1.5
        a.yaxis.labelpad = 1.7
    fig.savefig(destination, metadata={"Title": "Five-aircraft completion and six-aircraft retreat certificate"})
    if preview:
        fig.savefig(preview, dpi=270)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=FIGURES / "packing_geometry.pdf")
    parser.add_argument("--checker", type=Path, default=FIGURES.parent / "verify_six_vs_four.py")
    parser.add_argument("--preview", type=Path, help="Also render a PNG for presentation or inspection")
    args = parser.parse_args()
    render(args.checker, args.output, args.preview)
