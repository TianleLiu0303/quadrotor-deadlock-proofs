"""Run the complete recovery planner on a generated four-aircraft layout."""

import json

import numpy as np

from .geometry import Map
from .motion import simulate


def main():
    cell = 0.025
    y, x = np.indices((120, 160))
    x, y = cell * (x + .5), cell * (y + .5)
    free = (abs(y - 1.5) < .19) | (x < 1.10) | (x > 2.90)
    world = Map(~free, np.zeros(2), cell=cell)
    starts = np.array([[1.39, 1.5], [.35, 2.5], [2.61, 1.5], [3.65, .5]])
    goals = np.array([[3.65, 1.5], [3.65, 2.5], [.35, 1.5], [.35, .5]])
    metrics, _, _ = simulate(world, starts, goals)
    if not metrics["complete"] or metrics["trigger"] != "proved" or metrics["accepted_candidate"] is None:
        raise RuntimeError(f"Expected certified recovery: {metrics}")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
