"""Generate and verify matched-width passing controls for the 3+3 study."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np

from certificates.motion import certify_constant_jerk
from offset_recovery.dynamics import DT, FLIGHT_LIMITS, rollout, s_curve_controls


D = 0.27
WALL = 0.10
WIDTH = 2.10 * D
ALTITUDE = 0.50
LANES = D * np.array([0.03, 1.05, 2.07])
LOWER = np.array([-1.40, -WALL])
UPPER = np.array([1.60, WIDTH + WALL])
FORWARD_GOAL = 3.60 * D
REVERSE_GOAL = -2.50 * D
NOMINAL_LIMITS = (0.55, 1.40, 6.0)

# This small deterministic panel varies approach distances, the parked
# aircraft's axial lead, approach speed, and the side that yields space.
CASES = {
    "control_left_low": dict(lead=2.27, left_start=-0.85, right_start=3.25, speed=0.29),
    "control_left_high": dict(lead=2.32, left_start=-0.96, right_start=3.40, speed=0.33, flip_y=True),
    "control_right_low": dict(lead=2.35, left_start=-0.78, right_start=3.34, speed=0.30, flip_x=True),
    "control_right_high": dict(lead=2.42, left_start=-0.89, right_start=3.49, speed=0.34, flip_x=True, flip_y=True),
}


def profile(displacement, limits=FLIGHT_LIMITS):
    """Use one scalar profile so all aircraft share a segment parameter."""
    largest = float(np.linalg.norm(displacement, axis=-1).max())
    if largest == 0.0:
        return np.zeros((0, len(displacement), 3))
    unit = s_curve_controls(np.array([largest, 0.0]), limits)[:, 0] / largest
    return unit[:, None, None] * displacement[None, ...]


def configurations(lead, left_start, right_start, flip_x=False, flip_y=False):
    """Stagger the incoming row so one aircraft remains upstream.

    This leaves an axial buffer before entering the tightly packed state.
    Passing then proceeds from the open lane in order, without backing up.
    """
    roles = np.repeat([0, 1], 3)
    starts = np.column_stack((D * np.array([left_start, right_start])[roles], np.tile(LANES, 2)))
    goals = np.column_stack((np.array([FORWARD_GOAL, REVERSE_GOAL])[roles], np.tile(LANES, 2)))
    states = [starts]

    def move(*changes):
        target = states[-1].copy()
        for index, x, lane in changes:
            target[index] = [x, LANES[lane]]
        states.append(target)

    move((0, 0.0, 0), (1, 0.0, 1), (2, 0.0, 2), (3, lead * D, 0), (4, 1.10 * D, 1), (5, 1.10 * D, 2))
    move((3, lead * D, 2))
    move((0, FORWARD_GOAL, 0))
    move((4, 1.10 * D, 0))
    move((1, FORWARD_GOAL, 1))
    move((5, 1.10 * D, 1), (3, lead * D, 0))
    move((2, FORWARD_GOAL, 2))
    move((4, REVERSE_GOAL, 0), (5, REVERSE_GOAL, 1))
    move((4, REVERSE_GOAL, 1), (5, REVERSE_GOAL, 2))
    move((3, REVERSE_GOAL, 0))
    np.testing.assert_array_equal(states[-1], goals)

    xyz = np.empty((len(states), 6, 3))
    xyz[..., :2] = np.stack(states)
    xyz[..., 2] = ALTITUDE
    if flip_x:
        xyz[..., 0] = 1.10 * D - xyz[..., 0]
        xyz = xyz[:, [3, 4, 5, 0, 1, 2]]
    if flip_y:
        xyz[..., 1] = WIDTH - xyz[..., 1]
        xyz = xyz[:, [2, 1, 0, 5, 4, 3]]
    return xyz


def generate(case):
    """Return start state [N,3,3], goals [N,3], and nominal jerk [T,N,3]."""
    options = dict(CASES[case])
    speed = options.pop("speed")
    points = configurations(**options)
    parts = [profile(points[1] - points[0], (speed, *NOMINAL_LIMITS[1:]))]
    parts.extend(profile(end - start, NOMINAL_LIMITS) for start, end in zip(points[1:-1], points[2:]))
    initial = np.zeros((6, 3, 3))
    initial[:, 0] = points[0]
    return initial, points[-1], np.concatenate(parts)


def signed_velocity_lower(states):
    """A lower bound for signed longitudinal velocity at all times."""
    directions = np.repeat([1.0, -1.0], 3)
    v = states[..., 1, 0] * directions
    a = states[..., 2, 0] * directions
    return float(min(v.min(), (v[:-1] + 0.5 * DT * a[:-1]).min()))


def verify(initial, goals, controls):
    states = rollout(initial, controls)
    bounds = certify_constant_jerk(
        states, controls, DT, workspace_lower=LOWER, workspace_upper=UPPER,
        wall_clearance=WALL, pair_clearance=D, speed_limit=FLIGHT_LIMITS[0],
        acceleration_limit=FLIGHT_LIMITS[1], jerk_limit=FLIGHT_LIMITS[2],
    )
    np.testing.assert_allclose(states[-1, :, 0], goals, atol=2e-10, rtol=0.0)
    np.testing.assert_allclose(states[-1, :, 1:], 0.0, atol=2e-10, rtol=0.0)
    progress_bound = signed_velocity_lower(states)
    if not bounds.certified or progress_bound < -2e-10:
        raise RuntimeError((bounds, progress_bound))
    return {
        **asdict(bounds),
        "signed_longitudinal_velocity_lower_mps": progress_bound,
        "finish_s": len(controls) * DT,
        "ticks": len(controls),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, help="Directory for fixture arrays and evidence")
    args = parser.parse_args()
    if args.write is not None:
        args.write.mkdir(parents=True, exist_ok=True)
    results = {}
    for name in CASES:
        initial, goals, controls = generate(name)
        results[name] = verify(initial, goals, controls)
        if args.write is not None:
            np.savez_compressed(
                args.write / f"{name}.npz", initial=initial, goals=goals,
                nominal_jerk=controls, lower=LOWER, upper=UPPER, dt=DT,
            )
    report = json.dumps(results, indent=2)
    print(report)
    if args.write is not None:
        (args.write / "verified_controls.json").write_text(report + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
