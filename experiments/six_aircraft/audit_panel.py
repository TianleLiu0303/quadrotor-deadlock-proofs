"""Reintegrate stored controls and audit the paired six-aircraft result."""

import argparse
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np

from offset_recovery.dynamics import DT, arc_lengths, rollout
from .run_panel import ARMS, GOAL_RADIUS_M, RECOVERY_BUDGET_S, setup_approach, setback, verify, world_for


def audit(registry_file, matched, subsets_file, *, on_trace=None):
    """Audit each run once, optionally replaying its detector before closing the trace."""
    inputs = registry_file.read_bytes()
    registry = json.loads(inputs)
    digest = hashlib.sha256(inputs).hexdigest()
    archived = json.loads((matched / "summary.json").read_text(encoding="utf8"))
    subsets = json.loads(subsets_file.read_text(encoding="utf8"))
    assert digest == archived["registry_sha256"] == subsets["registry_sha256"]
    cases = {row["case"]: row for row in registry["crowded"]}
    records = {(row["case"], row["arm"]): row for row in archived["rows"]}
    assert len(records) == archived["trial_count"] == len(cases) * len(ARMS)
    assert set(cases) == {item["case"] for item in subsets["cases"]}
    assert subsets["certified"] == subsets["checked"] == 15 * len(cases)
    assert subsets["failures"] == 0
    assert subsets["minimum_signed_velocity_mps"] > -1e-8

    minimum_pair, minimum_wall = np.inf, np.inf
    per_policy = {arm: [] for arm in ARMS}
    for case, config in cases.items():
        world = world_for(config)
        initial, goals, nominal, _ = setup_approach(config)
        signs = np.sign(goals[:, 0] - initial[:, 0, 0])
        for arm in ARMS:
            row = records[case, arm]
            trigger = row["trigger"]
            trigger_tick = trigger["tick"]
            assert row["complete"] and 0.0 < row["solve_wall_s"] <= RECOVERY_BUDGET_S
            assert trigger["reason"] == ("certificate" if arm == "through_six" else "stagnation")
            assert not row["proof_at_trigger"]["pairs_and_four"]
            if arm == "through_six":
                for witness in trigger["witnesses"]:
                    assert witness["kind"] == "packing" and len(witness["aircraft"]) == 6
                    assert set(witness["aircraft"]) == set(witness["verifiers"])
                    assert witness["boundary_pair_max_m"] < config["separation_m"]
            run = matched / case / arm
            with np.load(run / "trace.npz", allow_pickle=False) as trace:
                commands = trace["jerk"]
                np.testing.assert_array_equal(trace["goals"], goals)
                np.testing.assert_array_equal(trace["signs"], signs)
                np.testing.assert_array_equal(trace["lower"], world.lower)
                np.testing.assert_array_equal(trace["upper"], world.upper)
                states = rollout(initial, commands)
                logged = trace["states"]
                np.testing.assert_allclose(states, logged, atol=2e-10, rtol=0)
                if on_trace is not None:
                    assert row == json.loads((run / "metrics.json").read_text(encoding="utf8"))
                    on_trace(config, arm, logged, row)
            bounds = verify(world, states, commands)
            assert bounds.certified
            assert np.all(np.linalg.norm(states[-1, :, 0] - goals, axis=1) <= GOAL_RADIUS_M)
            np.testing.assert_allclose(states[-1, :, 1:], 0.0, atol=1e-8, rtol=0)
            np.testing.assert_allclose(states[row["handoff_tick"], :, 1:], 0.0, atol=1e-8, rtol=0)
            first_stop = trigger_tick if row["guard_tick"] is None else row["guard_tick"]
            np.testing.assert_allclose(commands[:first_stop], nominal[:first_stop], atol=2e-10, rtol=0)
            distances = setback(states[trigger_tick:], commands[trigger_tick:], states[trigger_tick], signs)
            np.testing.assert_allclose(distances, row["retreat_m"], atol=1e-8, rtol=0)
            assert sum(distances > 1e-8) == row["retreat_count"] == 1
            assert np.isclose(len(commands) * DT, row["finish_s"], atol=1e-9, rtol=0)
            assert np.isclose(arc_lengths(states, commands, DT, 12).sum(), row["route_m"], atol=1e-9, rtol=0)
            minimum_pair = min(minimum_pair, bounds.pair_lower_m)
            minimum_wall = min(minimum_wall, bounds.wall_lower_m)
            per_policy[arm].append(row)

    controls = archived["controls"]
    assert len(controls) == len(registry["controls"]) == 4
    assert all(row["forward_only"] and row["safety"]["certified"] for row in controls)
    assert all(sum(row["geometry_alert_ticks"].values()) == 0 for row in controls)
    assert all(row["alerts"]["stagnation"]["reason"] == "stagnation" for row in controls)

    report = dict(registry_sha256=digest, crowded_layouts=len(cases), crowd_runs=len(records),
                  forward_controls=len(controls), forward_control_ticks=sum(r["verified_brake_ticks"] for r in controls),
                  geometric_control_alerts=0, raw_stagnation_control_alerts=4,
                  certified_subsets=subsets["certified"], subset_pair_bound_m=subsets["clearance_lower_m"],
                  minimum_pair_m=minimum_pair, minimum_wall_m=minimum_wall)
    report["policies"] = {}
    for name, rows in per_policy.items():
        report["policies"][name] = dict(
            safe_finishes=len(rows), certified=sum(r["trigger"]["reason"] == "certificate" for r in rows),
            before_guard=sum(r["trigger_phase"] == "nominal" for r in rows),
            trigger_median_s=median(r["trigger"]["tick"] * DT for r in rows),
            handoff_median_s=median(r["handoff_tick"] * DT for r in rows),
            finish_median_s=median(r["finish_s"] for r in rows),
            path_median_m=median(r["route_m"] for r in rows),
            maximum_solve_s=max(r["solve_wall_s"] for r in rows),
            maximum_detection_ms=max(r["detector_max_ms"] for r in rows),
        )
    report["paired_savings"] = {}
    for arm in ARMS[:-1]:
        rows = [(records[case, arm], records[case, "through_six"]) for case in cases]
        fields = {"trigger_s": lambda r: r["trigger"]["tick"] * DT,
                  "handoff_s": lambda r: r["handoff_tick"] * DT,
                  "finish_s": lambda r: r["finish_s"], "path_m": lambda r: r["route_m"]}
        savings = {name: [measure(a) - measure(b) for a, b in rows] for name, measure in fields.items()}
        for name in ("trigger_s", "handoff_s", "finish_s"):
            assert all(value > 0.0 for value in savings[name])
        assert max(map(abs, savings["path_m"])) < 1e-8
        report["paired_savings"][arm] = {name: [min(v), median(v), max(v)] for name, v in savings.items()}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("matched", type=Path)
    parser.add_argument("subset_audit", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = audit(args.registry, args.matched, args.subset_audit)
    args.output.write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")
    print(json.dumps(data, indent=2))
