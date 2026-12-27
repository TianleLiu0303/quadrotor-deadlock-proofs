"""Render both README animations with one shared drawing and encoding pass."""
import argparse
from functools import cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

import verify_six_vs_four as packing
from .replay import METHODS, TRAIL_SAMPLES, evaluate, load

OUT = Path(__file__).resolve().parent
WIDTH = 1200
INK, MUTED, RULE = "#122C42", "#425D73", "#CFDBE4"
BLUE, AMBER, TEAL, RED = "#1467AA", "#BE510D", "#007267", "#B03343"
TEAM = (BLUE, AMBER, "#427B36", "#7944A7", "#138591", INK)


@cache
def font(size, bold):
    name = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    try:
        return ImageFont.truetype(name, 2 * size)
    except OSError:
        from matplotlib import get_data_path
        return ImageFont.truetype(str(Path(get_data_path())/"fonts"/"ttf"/name), 2 * size)


class Canvas:
    def __init__(self, height):
        self.im = Image.new("RGB", (2 * WIDTH, 2 * height), "white")
        self.draw = ImageDraw.Draw(self.im)

    def text(self, x, y, s, size=18, color=INK, bold=False, anchor="lm"):
        self.draw.text((2*x, 2*y), s, color, font(size, bold), anchor=anchor)

    def line(self, points, color=RULE, width=1):
        self.draw.line([(2*x, 2*y) for x, y in points], color, 2 * width, joint="curve")

    def box(self, x, y, w, h, color):
        self.draw.rectangle((2*x, 2*y, 2*(x+w), 2*(y+h)), color)

    def dot(self, x, y, r, fill, edge=None, width=1):
        self.draw.ellipse((2*(x-r), 2*(y-r), 2*(x+r), 2*(y+r)), fill, edge, width*2)

    def image(self):
        return self.im.resize((WIDTH, self.im.height//2), Image.Resampling.LANCZOS)


def packing_frames():
    """The right panel first shows the obstruction, then a separate feasible path."""
    report = packing.check()
    print("Fig. 2 squared bound:", report["six_aircraft_squared_bound_at_allowance_decimal"])
    five, six = packing.FLEET[1:], packing.FLEET
    paths = [np.array(p, float) for p in (packing.five_path(five), packing.six_path(six))]

    def frame(t):
        cv = Canvas(478)
        cv.text(32, 40, "When does retreat become necessary?", 29, INK, True)
        for x, side, label in [(814, 0, "Eastbound"), (985, 1, "Westbound")]:
            cv.dot(x, 40, 8, TEAM[side])
            cv.text(x+17, 40, label, 18, MUTED)
        cv.line([(32, 81), (1168, 81)])
        cv.line([(600, 105), (600, 395)])
        for side, (agents, path) in enumerate(zip((five, six), paths)):
            left = 32 + side*585
            blocked = side and t < 2.3
            start = 2.3 if side else .5
            phase = np.clip((t-start)/(10.5-start), 0, 1) * (len(path)-1)
            k = min(int(phase), len(path)-2)
            q = path[k] + packing.progress(phase-k)*(path[k+1]-path[k])
            title = "Five can pass" if not side else "At least one must retreat"
            cv.text(left, 120, title, 25, INK, True)
            cv.text(left+550, 120, "F1 removed" if not side else "All six present", 18, MUTED, anchor="rm")
            cv.box(left, 163, 550, 174, "#EFF5F9")
            for y in packing.LANES:
                row = 250 + (1.05-float(y))*76
                cv.line([(left, row), (left+550, row)], RULE, 1)
            if blocked:
                for y in range(164, 336, 14):
                    cv.line([(left+275, y), (left+275, y+7)], RED, 3)

            def xy(point):
                return left+275+(point[0]-.55)*76, 250+(1.05-point[1])*76

            for agent, target in zip(agents, path[-1]):
                cv.dot(*xy(target), 8, "white", TEAM[agent[0]], 2)
            for i, (direction, rank) in enumerate(agents):
                x, y = xy(q[i])
                start_xy = xy(path[k, i])
                if start_xy != (x, y):
                    cv.line([start_xy, (x, y)], TEAM[direction], 3)
                if side and (direction, rank) == (1, 0):
                    cv.dot(x, y, 22, None, AMBER, 2)
                cv.dot(x, y, 18, TEAM[direction], "white", 2)
                label = ("F" if direction == 0 else "R") + str(rank+1)
                cv.text(x, y, label, 15, "white", True, "mm")

            if blocked:
                msg, color = "No safe passage with a 0.10d retreat cap", RED
            elif side:
                msg = "R1 backs up by 1.15d" if k == 0 else "One retreat opens a route for all six"
                color = AMBER
            else:
                msg, color = "The vacant row lets each pair pass", TEAL
            if t >= 10.5:
                msg, color = ("All six arrive after one retreat" if side else "All five arrive without retreat"), TEAL
            cv.text(left, 375, msg, 21, color, True)
        cv.box(0, 414, WIDTH, 64, "#EFF5F9")
        cv.text(32, 446, "Fig. 2    /    Construction phases", 18, INK, True)
        cv.text(1168, 446, "Rings mark goals     ·     d is the required separation", 18, MUTED, anchor="rm")
        return cv.image()

    return frame, [50]*210 + [1100], (0, 3, 10.5)


def flight_frames():
    """Replay the three records on one clock at 2.5x, without rescaling a run."""
    scene = load()
    finish = max(run["finish_s"] for run in scene["methods"].values())
    scale = 112

    def frame(t):
        cv = Canvas(764)
        t = min(2.5*t, finish)
        cv.text(30, 37, "Six aircraft in a single-lane passage", 29, INK, True)
        cv.text(30, 77, "Same starts and goals     /     0.40 m passage     /     2.5× playback", 18, MUTED)
        cv.text(1170, 38, f"{t:05.2f} s", 29, BLUE, True, "rm")
        cv.text(1170, 76, "Simulation time", 17, MUTED, anchor="rm")
        cv.box(30, 108, 1140, 4, RULE)
        cv.box(30, 108, 1140*t/finish, 4, BLUE)
        for row, (key, name) in enumerate(METHODS.items()):
            run = scene["methods"][key]
            end = run["finish_s"]
            cy = 202 + row*200
            cv.text(30, cy-44, name, 23, INK, True)
            cv.text(30, cy-4, "Finish", 18, MUTED)
            cv.text(30, cy+28, "Team path", 18, MUTED)
            cv.text(145, cy-4, f"{end:.3f} s", 19, INK, True)
            cv.text(145, cy+28, f"{run['route_m']:.3f} m", 19, INK, True)
            done = t >= end
            color = TEAL if done else BLUE
            cv.dot(36, cy+65, 6, color)
            cv.text(52, cy+65, "Complete" if done else "In progress", 17, color, True)
            cv.line([(30, cy+111), (1170, cy+111)])

            def xy(a):
                return np.asarray(a)[..., :2]*[scale, -scale]+[848, cy]

            for lo, hi in scene["walls"]:
                x, y = xy(lo)
                u, v = xy(hi)
                top = max(v, cy-70)
                cv.box(x, top, u-x, min(y, cy+92)-top, "#E4EBF1")
                edge = y if lo[1] > 0 else v
                cv.line([(x, edge), (u, edge)], "#9AAFC0", 2)
            for (x, y), ink in zip(xy(scene["starts"]), TEAM):
                cv.dot(x, y, 6, "white", ink, 2)
            for (x, y), ink in zip(xy(scene["goals"]), TEAM):
                cv.text(x, y, "×", 24, ink, True, "mm")
            if "berth_m" in run:
                cv.text(*xy(run["berth_m"]), "◇", 27, AMBER, True, "mm")
            dt = run["dt"]
            q = evaluate(run["states"], run["jerk"], dt, t)
            current = xy(q[:, 0])
            history = xy(run["trail"][:1+int(min(t,end)*TRAIL_SAMPLES/dt)])
            for i, ((x, y), ink) in enumerate(zip(current, TEAM)):
                tail = [*history[:, i], (x, y)]
                cv.line(tail, ink, 2)
                if not done:
                    cv.line(tail[-42:], ink, 4)
            for i, ((x, y), ink) in enumerate(zip(current, TEAM)):
                cv.dot(x, y, 13, ink, "white", 1)
                cv.text(x, y, str(i+1), 16, "white", True, "mm")
        cv.text(30, 738, "Fig. 3    /    Shared finish", 17, INK, True)
        cv.text(1170, 738, "○  Start       ×  Goal       ◇  Berth       6  Eastbound       1–5  Westbound", 17, MUTED, anchor="rm")
        return cv.image()

    # 0.10 s steps, then a final 0.05 s step. Pause at both endpoints.
    return frame, [440] + [40]*243 + [20, 1100], (1.4, 4, 9.8)


def save(path, frame, delays, samples):
    # A fixed palette keeps static regions unchanged between frames.
    height = frame(0).height
    atlas = Image.new("RGB", (WIDTH, height*len(samples)))
    for i, t in enumerate(samples):
        atlas.paste(frame(t), (0, height*i))
    palette = atlas.quantize(colors=192)
    step_ms = delays[1]  # The first frame can include a pause.
    frames = (frame(i*step_ms/1000).quantize(palette=palette, dither=Image.Dither.NONE)
              for i in range(len(delays)))
    next(frames).save(path, save_all=True, append_images=frames, duration=delays,
                      disposal=1, loop=0, optimize=True)
    with Image.open(path) as gif:
        assert gif.info["loop"] == 0 and gif.n_frames > 100
        elapsed = 0
        for i in range(gif.n_frames):
            gif.seek(i)
            elapsed += gif.info["duration"]
        assert elapsed == sum(delays)
        print(path.name, gif.n_frames, "frames,", elapsed, "ms")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    dest = parser.parse_args().output
    dest.mkdir(exist_ok=True, parents=True)
    save(dest/"five_vs_six.gif", *packing_frames())
    save(dest/"fig3_single_lane.gif", *flight_frames())
