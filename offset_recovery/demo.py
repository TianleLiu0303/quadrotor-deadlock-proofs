"""Check an exchange witness and parking candidates on a synthetic map."""

import json

import numpy as np

from .geometry import Map, Sections
from .staged import parking_points


def main():
    cell = 0.025
    y, x = np.indices((80, 120))
    x, y = cell * (x + 0.5), cell * (y + 0.5)
    free = (abs(y - 1.0) < 0.19) | (x < 0.70) | (x > 2.30)
    world = Map(~free, np.zeros(2), cell=cell)

    left, right = np.array([[1.0, 1.0], [2.0, 1.0]])
    goals = np.array([[2.65, 1.0], [0.35, 1.0], [0.40, 1.60]])
    axis = np.array([[0.20, 1.0], [2.80, 1.0]])
    witness = Sections(world, axis).check(left, right, goals[0], goals[1], cap=0.)
    if witness is None or not witness["proved"]:
        raise RuntimeError("The opposing pair should certify on this map")

    start = np.array([0.40, 1.0])
    through = world.route(right, goals[1])
    if through is None:
        raise RuntimeError("The unoccupied corridor should connect the given points")
    candidates = parking_points(world, start, np.array([left, right]), [through], goals)
    reachable = [point for point in candidates if world.route(start, point, [left, right]) is not None]
    if not reachable:
        raise RuntimeError("The open room should have a reachable parking candidate")

    print(json.dumps({
        "exchange_witness": witness,
        "shortlisted_parking_points": len(candidates),
        "reachable_parking_points": len(reachable),
        "first_reachable_point_m": reachable[0].tolist(),
    }, indent=2))


if __name__ == "__main__":
    main()
