"""Render the first-advance bounds using a constructed, normalized example."""

from itertools import combinations
from math import hypot, sqrt
from pathlib import Path
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt


FORWARD = "#135988"
REVERSE = "#A24B26"
INK = "#243343"
GUIDE = "#748496"
EDGE = "#647586"
COLLISION = "#A53238"

ELL, WIDTH, DISTANCE = 0.0, 1.25, 1.0
H, DELTA = .32, .08
INITIAL = {"F_1": (0.00, .09), "F_2": (-.20, 1.13),
           "R_1": (1.09, .09), "R_2": (.93, 1.13)}

gaps = [INITIAL[f"R_{rank}"][0] - INITIAL[f"F_{rank}"][0] for rank in (1, 2)]
G_MIN, G_MAX = min(gaps), max(gaps)
SPREAD = H + DELTA + max(abs(INITIAL[f"{group}_1"][0] - INITIAL[f"{group}_2"][0])
                         for group in ("F", "R"))
BETA = sqrt(DISTANCE**2 - SPREAD**2)
LOWER_TOP = ELL + WIDTH - BETA
FIRST_HIT = {"F_1": (INITIAL["F_1"][0] + H, LOWER_TOP),
             "F_2": (INITIAL["F_2"][0] - DELTA, ELL + WIDTH),
             "R_1": (INITIAL["R_1"][0] + DELTA, ELL),
             "R_2": (INITIAL["R_2"][0] + DELTA, ELL + WIDTH)}


def check_example():
    assert all(hypot(x - u, y - v) >= DISTANCE - 1e-12
               for (x, y), (u, v) in combinations(INITIAL.values(), 2))
    assert 2 * H <= G_MIN and hypot(G_MAX + DELTA - H, WIDTH - BETA) < DISTANCE
    for name, (x, _) in FIRST_HIT.items():
        direction = 1 if name[0] == "F" else -1
        progress = direction * (x - INITIAL[name][0])
        assert -DELTA - 1e-12 <= progress <= H + 1e-12
    for name_a, name_b in combinations(FIRST_HIT, 2):
        x, y = FIRST_HIT[name_a]
        u, v = FIRST_HIT[name_b]
        obstructed_pair = {name_a, name_b} == {"F_1", "R_1"}
        assert (hypot(x - u, y - v) < DISTANCE - 1e-12) == obstructed_pair


def arrow(ax, tail, head, *, color=INK, style="<->", width=.72):
    ax.annotate("", xy=head, xytext=tail,
                arrowprops=dict(arrowstyle=style, color=color, linewidth=width,
                                mutation_scale=8, shrinkA=0, shrinkB=0),
                annotation_clip=False)


def guide(ax, x, y):
    ax.plot(x, y, color=GUIDE, linewidth=.56, dashes=(2.1, 2.0), zorder=2)


def point(ax, name, location, offset, active=False):
    x, y = location
    color = FORWARD if name[0] == "F" else REVERSE
    if active:
        ax.scatter(x, y, s=51, linewidth=.8, facecolors="white", edgecolors=color,
                   zorder=6, clip_on=False)
    ax.scatter(x, y, s=21, linewidth=.75, facecolors=color, edgecolors="white",
               zorder=7, clip_on=False)
    ax.annotate("$" + name + "$", (x, y), xytext=offset, textcoords="offset points",
                color=color, ha="right" if offset[0] < 0 else "left",
                va="center", annotation_clip=False, zorder=8)


def strip(ax, title, ylim):
    ax.set(xlim=(-.68, 1.74), ylim=ylim)
    ax.set_axis_off()
    ax.text(-.66, ylim[1] - .07, title, weight="bold", va="top", fontsize=8.2)
    ax.axhspan(ELL, ELL + WIDTH, facecolor="#F3F6F9", zorder=0)
    for y in (ELL, ELL + WIDTH):
        ax.plot((-.58, 1.58), (y, y), color=EDGE, linewidth=.85, zorder=3)


def horizontal_gap(ax, a, b, height, label):
    for x, y in (a, b):
        guide(ax, (x, x), (y, height))
    arrow(ax, (a[0], height), (b[0], height))
    ax.text((a[0] + b[0]) / 2, height + .046, label, ha="center", va="bottom")


def vertical_gap(ax, left, right, x, label, *, side):
    for xx, yy in (left, right):
        guide(ax, (xx, x), (yy, yy))
    arrow(ax, (x, left[1]), (x, right[1]))
    ax.annotate(label, (x, (left[1] + right[1]) * .5), xytext=(side * 3, 0),
                textcoords="offset points", ha="right" if side < 0 else "left",
                va="center")


def initial_panel(ax):
    strip(ax, "(a) Reference state", (-.15, 1.94))
    arrow(ax, (-.26, 1.44), (.29, 1.44), color=FORWARD, style="->")
    arrow(ax, (1.37, 1.44), (.82, 1.44), color=REVERSE, style="->")
    ax.text(.015, 1.51, r"$F$ moves along $+x$", color=FORWARD, ha="center")
    ax.text(1.095, 1.51, r"$R$ moves along $-x$", color=REVERSE, ha="center")
    horizontal_gap(ax, INITIAL["F_2"], INITIAL["R_2"], .81, r"$G$")
    horizontal_gap(ax, INITIAL["F_1"], INITIAL["R_1"], .38, r"$g$")
    vertical_gap(ax, (1.52, ELL), (1.52, ELL + WIDTH), 1.52, r"$W$", side=1)
    ax.text(1.56, ELL + WIDTH + .029, r"$\ell+W$", ha="center", va="bottom",
            color=GUIDE, fontsize=7.0)
    ax.text(1.56, ELL - .026, r"$\ell$", ha="center", va="top",
            color=GUIDE, fontsize=7.0)
    for name, position in INITIAL.items():
        point(ax, name, position, (-4, 0) if name[0] == "F" else (4, 0))


def progress_bands(ax):
    band_y = -.215
    for name, direction, color in (("F_1", 1, FORWARD), ("R_1", -1, REVERSE)):
        x0 = INITIAL[name][0]
        lo, hi = x0 - direction * DELTA, x0 + direction * H
        ax.plot((lo, hi), (band_y, band_y), color=color, linewidth=3.2,
                solid_capstyle="butt")
        for x, sign in ((lo, r"$-\delta$"), (hi, r"$h$")):
            ax.plot((x, x), (band_y - .048, band_y + .048), color=color, linewidth=.8)
            ax.text(x, band_y - .068, sign, color=color, va="top", ha="center", fontsize=7.2)
        ax.plot((x0, x0), (band_y + .052, band_y + .10), color=GUIDE, linewidth=.65)
    ax.text(-.64, band_y, r"$s_{F_1}$ band", ha="left", va="center", color=FORWARD)
    ax.text(1.31, band_y, r"$s_{R_1}$ band", ha="left", va="center", color=REVERSE)


def boundary_panel(ax):
    strip(ax, r"(b) Hypothetical first advance to $h$", (-.80, 1.72))
    ax.axhspan(ELL, LOWER_TOP, facecolor="#E8F0F6", zorder=1)
    ax.axhspan(ELL + BETA, ELL + WIDTH, facecolor="#E8F0F6", zorder=1)
    guide(ax, (-.58, 1.58), (LOWER_TOP, LOWER_TOP))
    guide(ax, (-.58, 1.58), (ELL + BETA, ELL + BETA))

    f1, f2 = FIRST_HIT["F_1"], FIRST_HIT["F_2"]
    r1, r2 = FIRST_HIT["R_1"], FIRST_HIT["R_2"]
    horizontal_gap(ax, f2, f1, .965, r"$S$")
    vertical_gap(ax, f1, f2, -.45, r"$\beta$", side=-1)
    vertical_gap(ax, r1, f1, 1.47, r"$W-\beta$", side=1)

    ax.plot((f1[0], r1[0]), (f1[1], r1[1]), color=COLLISION,
            linewidth=1.25, dashes=(3, 2), zorder=4)
    ax.text(.79, .31, r"$<d$", color=COLLISION, ha="center", va="bottom", zorder=5)
    point(ax, "F_1", f1, (5, 4), active=True)
    point(ax, "F_2", f2, (4, 2.6))
    point(ax, "R_1", r1, (4, 6))
    point(ax, "R_2", r2, (4, 2.6))
    progress_bands(ax)

    gap_y = -.54
    arrow(ax, (f1[0], gap_y), (r1[0], gap_y))
    ax.text((f1[0] + r1[0]) / 2, gap_y - .068,
            r"$\Delta x\leq G+\delta-h$", ha="center", va="top")


def main(destination):
    check_example()
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 7.7,
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "pdf.use14corefonts": False,
        "text.color": INK,
    })
    fig, axes = plt.subplots(2, 1, figsize=(3.42, 2.60),
                             gridspec_kw={"height_ratios": (2.09, 2.52)})
    fig.subplots_adjust(left=.026, right=.989, bottom=.028, top=.992, hspace=.08)
    initial_panel(axes[0])
    boundary_panel(axes[1])
    fig.savefig(destination, metadata={"Title": "Four-aircraft first-advance bounds"})
    plt.close(fig)


if __name__ == "__main__":
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("packing_geometry.pdf")
    main(destination)
