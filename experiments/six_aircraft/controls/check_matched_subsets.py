"""Replay each four-aircraft subset at the registered six-aircraft trigger."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from certificates.motion import certify_constant_jerk
from offset_recovery.dynamics import DT, FLIGHT_LIMITS, rollout
from .scenarios import profile
from verify_six_vs_four import GOALS, LANES, STARTS, four_path


TOLERANCE = 2e-10


def signed_progress_lower(states, signs):
    velocity = signs * states[..., 1, 0]
    acceleration = signs * states[..., 2, 0]
    return float(min(velocity.min(), (velocity[:-1] + 0.5 * DT * acceleration[:-1]).min()))


def subset(case, state, brake, stopped, goals, signs, members):
    agents = [(i // 3, i % 3) for i in members]
    lane_y = dict(zip(LANES, goals[:3, 1]))
    points = np.array([[
        [
            stopped[i, 0, 0] if x == STARTS[side]
            else goals[i, 0] if x == GOALS[side]
            else case["separation_m"] * float(x),
            lane_y[y],
            goals[i, 2],
        ]
        for i, (side, _), (x, y) in zip(members, agents, phase)
    ] for phase in four_path(agents)])
    np.testing.assert_allclose(points[0], stopped[members, 0], atol=TOLERANCE, rtol=0)
    commands = np.concatenate([brake[:, members]] + [
        profile(end - start) for start, end in zip(points[:-1], points[1:])
    ])
    states = rollout(state[members], commands)
    bounds = certify_constant_jerk(
        states, commands, DT, workspace_lower=np.array(case["lower"]),
        workspace_upper=np.array(case["upper"]), wall_clearance=case["wall_clearance_m"],
        pair_clearance=case["separation_m"], speed_limit=FLIGHT_LIMITS[0],
        acceleration_limit=FLIGHT_LIMITS[1], jerk_limit=FLIGHT_LIMITS[2],
    )
    progress = signed_progress_lower(states, signs[members])
    goal_error = float(np.abs(states[-1, :, 0] - goals[members]).max())
    rest_error = float(np.abs(states[-1, :, 1:]).max())
    return dict(
        aircraft=members.tolist(), certified=bounds.certified and progress >= -TOLERANCE
        and goal_error <= TOLERANCE and rest_error <= TOLERANCE,
        continuous_motion_certified=bounds.certified, minimum_clearance_m=bounds.pair_lower_m,
        minimum_signed_velocity_mps=progress, endpoint_error_m=goal_error,
        rest_error=rest_error, duration_s=len(commands) * DT,
    )


def inspect(case, folder):
    metrics = json.loads((folder / "metrics.json").read_text(encoding="utf-8"))
    if metrics["trigger"]["reason"] != "certificate" or not any(
        len(witness["aircraft"]) == 6 for witness in metrics["trigger"]["witnesses"]
    ):
        raise ValueError("The selected event is not a six-aircraft certificate")
    with np.load(folder / "trace.npz") as trace:
        np.testing.assert_array_equal(trace["lower"], case["lower"])
        np.testing.assert_array_equal(trace["upper"], case["upper"])
        np.testing.assert_array_equal(trace["dt"], DT)
        np.testing.assert_array_equal(trace["signs"], [1, 1, 1, -1, -1, -1])
        np.testing.assert_array_equal(trace["goals"][:, :2], case["goals"])
        state_index = metrics["trigger"]["tick"]
        brake_ticks = metrics["brake_ticks"] if metrics["trigger_phase"] == "nominal" else 0
        state = trace["states"][state_index]
        stopped = trace["states"][state_index + brake_ticks]
        brake = trace["jerk"][state_index:state_index + brake_ticks]
        np.testing.assert_allclose(rollout(state, brake)[-1], stopped, atol=TOLERANCE, rtol=0)
        np.testing.assert_allclose(stopped[:, 1:], 0.0, atol=TOLERANCE, rtol=0)
        outcomes = []
        for group in itertools.combinations(range(6), 4):
            try:
                outcome = subset(case, state, brake, stopped, trace["goals"], trace["signs"], np.array(group))
            except (AssertionError, RuntimeError, ValueError) as error:
                outcome = dict(aircraft=list(group), certified=False, error=str(error))
            outcomes.append(outcome)
    return dict(case=case["case"], trigger_tick=state_index, trigger_phase=metrics["trigger_phase"],
                replayed_brake_ticks=brake_ticks, subsets=outcomes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("matched", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    payload = args.manifest.read_bytes()
    manifest = json.loads(payload)
    cases = []
    for case in manifest["crowded"]:
        try:
            result = inspect(case, args.matched / case["case"] / "through_six")
        except (AssertionError, KeyError, RuntimeError, ValueError) as error:
            result = dict(case=case["case"], error=str(error), subsets=[
                dict(aircraft=list(group), certified=False)
                for group in itertools.combinations(range(6), 4)
            ])
        cases.append(result)
    subsets = [entry for case in cases for entry in case["subsets"]]
    certified = [entry for entry in subsets if entry["certified"]]
    report = dict(
        registry_sha256=hashlib.sha256(payload).hexdigest(), trials=len(cases), checked=len(subsets),
        certified=len(certified), failures=len(subsets) - len(certified),
        clearance_lower_m=min((entry["minimum_clearance_m"] for entry in certified), default=None),
        minimum_signed_velocity_mps=min(
            (entry["minimum_signed_velocity_mps"] for entry in certified), default=None,
        ),
        cases=cases,
    )
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in report.items() if key != "cases"}))


if __name__ == "__main__":
    main()
