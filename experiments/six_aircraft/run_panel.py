"""Paired online trigger ablation under a shared verified strip recovery."""

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np

from certificates.motion import certify_constant_jerk
from certificates.straight_passage import linear_exchange_proofs, packing_proofs
from offset_recovery.dynamics import DT, FLIGHT_LIMITS, arc_lengths, rollout, s_curve_controls
from offset_recovery.motion import rest, split_brake
from .strip_recovery import recover


ARMS = ("stagnation", "pairs_and_four", "through_six")
GROUP_SIZES = {"stagnation": (), "pairs_and_four": (2,), "through_six": (2, 3)}
LOOKAHEAD_M = 1.10
STALL_WINDOW_TICKS = 10
STALL_ADVANCE_M = 0.04
GOAL_RADIUS_M = 0.08
RECOVERY_BUDGET_S = 8.5
HORIZON_TICKS = round(120 / DT)
EPS = 1e-8


def world_for(case):
    """A finite rectangular passage. Bounds already include the walls."""
    return SimpleNamespace(
        lower=np.array(case["lower"], dtype=float),
        upper=np.array(case["upper"], dtype=float),
        walls=np.empty((0, 2, 2)),
        radius=case["wall_clearance_m"],
        separation=case["separation_m"],
        speed=FLIGHT_LIMITS[0],
    )


def verify(world, states, commands):
    return certify_constant_jerk(
        states, commands, DT, workspace_lower=world.lower,
        workspace_upper=world.upper, obstacles=world.walls,
        wall_clearance=world.radius, pair_clearance=world.separation,
        speed_limit=FLIGHT_LIMITS[0], acceleration_limit=FLIGHT_LIMITS[1],
        jerk_limit=FLIGHT_LIMITS[2], state_atol=2e-10,
    )


def backup(world, state):
    for half_ticks in range(2, 17):
        commands = split_brake(state, half_ticks)
        if np.linalg.norm(commands, axis=-1).max() > FLIGHT_LIMITS[2]:
            continue
        states = rollout(state, commands)
        if np.max(np.abs(states[-1, :, 1:])) <= EPS and verify(world, states, commands).certified:
            return commands
    return None


def snapshot_witnesses(world, positions, goals, signs, tick, release, arm):
    """Recompute geometry at each observer, then retain unanimous witnesses."""
    if arm == "stagnation":
        return []
    peer_distance = np.linalg.norm(positions[:, None] - positions, axis=-1)
    released = tick >= release
    votes = {}
    for observer in np.flatnonzero(released):
        peers = np.flatnonzero(released & (peer_distance[observer] <= LOOKAHEAD_M))
        proposals = list(linear_exchange_proofs(world, positions, goals, peers, observer, GOAL_RADIUS_M))
        for k in GROUP_SIZES[arm]:
            proposals.extend(packing_proofs(world, positions, goals, peers, observer, GOAL_RADIUS_M, group_size=k))
        for witness in proposals:
            members = tuple(witness["aircraft"])
            if witness["axis"] != 0 or not np.array_equal(signs[list(members)], witness["signs"]):
                continue
            votes.setdefault(members, {})[int(observer)] = witness
    agreeing = []
    for members, records in sorted(votes.items()):
        if set(records) == set(members):
            witness = {key: value for key, value in records[members[0]].items() if key != "observer"}
            witness["verifiers"] = sorted(records)
            agreeing.append(witness)
    return agreeing


def stagnation_pair(history, goals, signs, releases):
    tick = len(history) - 1
    if tick < STALL_WINDOW_TICKS:
        return None
    start = tick - STALL_WINDOW_TICKS
    p = history[-1][:, 0, :2]
    progress = (p[:, 0] - history[start][:, 0, 0]) * signs
    remaining = (goals[:, 0] - p[:, 0]) * signs
    blocked = (releases <= start) & (progress <= STALL_ADVANCE_M) & (remaining > GOAL_RADIUS_M)
    for i in np.flatnonzero(blocked & (signs > 0)):
        for j in np.flatnonzero(blocked & (signs < 0)):
            if np.linalg.norm(p[i] - p[j]) <= LOOKAHEAD_M:
                return [int(i), int(j)]
    return None


def setup_approach(case):
    starts = np.asarray(case["starts"], dtype=float)
    goals = np.asarray(case["goals"], dtype=float)
    releases = np.asarray(case["release_ticks"], dtype=int)
    targets = np.column_stack((goals, np.full(len(starts), 0.5)))
    initial = rest(starts)
    limits = (case["approach_speed_mps"], *FLIGHT_LIMITS[1:])
    controls = [s_curve_controls(goal - q[0], limits) for goal, q in zip(targets, initial, strict=True)]
    nominal = np.zeros((max(r + len(c) for r, c in zip(releases, controls, strict=True)), len(starts), 3))
    for i, (release, flight) in enumerate(zip(releases, controls, strict=True)):
        nominal[release:release + len(flight), i] = flight
    return initial, targets, nominal, releases


def setback(states, commands, reference, signs):
    """Maximum signed axial setback, including any interior cubic extremum."""
    furthest_back = np.min(states[:, :, 0, 0] * signs, axis=0)
    for k, command in enumerate(commands):
        for i, ((x, v, a), j) in enumerate(zip(states[k, :, :, 0], command[:, 0], strict=True)):
            if abs(j) > 1e-10:
                discriminant = a * a - 2 * j * v
                roots = () if discriminant < 0.0 else ((-a - math.sqrt(discriminant)) / j,
                                                        (-a + math.sqrt(discriminant)) / j)
            elif abs(a) > 1e-10:
                roots = (-v / a,)
            else:
                roots = ()
            for t in roots:
                if 0.0 < t < DT:
                    axial = x + t * (v + t * (0.5 * a + t * j / 6))
                    furthest_back[i] = min(furthest_back[i], signs[i] * axial)
    return np.maximum(reference[:, 0, 0] * signs - furthest_back, 0.0)


def run_case(case, arm, out):
    world = world_for(case)
    initial, goals, nominal, releases = setup_approach(case)
    signs = np.sign(goals[:, 0] - initial[:, 0, 0])
    history = [initial]
    executed = []
    reserve = backup(world, initial)
    if reserve is None:
        raise ValueError(f"No initial verified hold: {case['case']}")
    guarded = False
    timing = []
    guard_tick = None
    trigger = None
    zero = np.zeros_like(nominal[0])
    nominal_ticks = 0
    brake_ticks = 0

    def execute(commands, states=None):
        trace = rollout(history[-1], commands) if states is None else states
        executed.extend(commands)
        history.extend(trace[1:])

    while len(executed) < HORIZON_TICKS:
        tick = len(executed)
        state = history[-1]
        start = perf_counter()
        witnesses = snapshot_witnesses(world, state[:, 0, :2], goals[:, :2], signs, tick, releases, arm)
        timing.append((perf_counter() - start) * 1000)
        if witnesses:
            trigger = {"reason": "certificate", "tick": tick, "witnesses": witnesses}
        else:
            pair = stagnation_pair(history, goals, signs, releases)
            if pair is not None:
                trigger = {"reason": "stagnation", "tick": tick, "pair": pair, "witnesses": []}
        if trigger is not None:
            break
        if guarded:
            execute(zero[None])
            continue
        if nominal_ticks >= len(nominal):
            break
        command = nominal[nominal_ticks:nominal_ticks + 1]
        one = rollout(state, command)
        next_reserve = backup(world, one[-1]) if verify(world, one, command).certified else None
        if next_reserve is None:
            guard_tick = tick
            brake_ticks += len(reserve)
            execute(reserve)
            reserve = backup(world, history[-1])
            if reserve is None:
                raise RuntimeError("A verified brake must end in a verifiable hold")
            guarded = True
        else:
            execute(command, one)
            nominal_ticks += 1
            reserve = next_reserve

    recovery = None
    recovery_info = {}
    solve_elapsed = None
    handoff_tick = None
    trigger_state = None
    proof_for_trigger = {"pairs_and_four": [], "through_six": []}
    if trigger is not None:
        trigger_state = history[-1]
        # Cross-check the information available at each policy's decision state.
        for candidate in proof_for_trigger:
            proof_for_trigger[candidate] = snapshot_witnesses(
                world, trigger_state[:, 0, :2], goals[:, :2], signs, trigger["tick"], releases, candidate,
            )
        if np.max(np.abs(trigger_state[:, 1:])) > EPS:
            brake_ticks += len(reserve)
            execute(reserve)
        stopped = history[-1]
        if np.max(np.abs(stopped[:, 1:])) > EPS:
            raise RuntimeError("Recovery starts from a verified hold")
        began = perf_counter()
        recovery, recovery_info = recover(stopped, goals, world, budget_s=RECOVERY_BUDGET_S)
        solve_elapsed = perf_counter() - began
        if recovery is not None and solve_elapsed <= RECOVERY_BUDGET_S:
            if not verify(world, rollout(stopped, recovery), recovery).certified:
                raise RuntimeError("Shared solver returned an uncertified recovery")
            execute(np.zeros((math.ceil(solve_elapsed / DT), len(goals), 3)))
            handoff_tick = len(executed)
            execute(recovery)
        elif recovery is not None:
            recovery_info = dict(recovery_info, status="budget_exhausted")
    states, commands = np.asarray(history), np.asarray(executed)
    bounds = verify(world, states, commands)
    arrived = np.linalg.norm(states[-1, :, 0] - goals, axis=1) <= GOAL_RADIUS_M
    at_rest = np.linalg.norm(states[-1, :, 1], axis=1) <= 1e-6
    complete = bool(bounds.certified and np.all(arrived & at_rest) and len(commands) <= HORIZON_TICKS)
    distances = None if trigger_state is None else setback(states[trigger["tick"]:], commands[trigger["tick"]:], trigger_state, signs)
    result = dict(
        case=case["case"], arm=arm, trigger=trigger, proof_at_trigger=proof_for_trigger,
        trigger_phase=None if trigger is None else ("after_brake" if guarded else "nominal"),
        trigger_speed_mps=None if trigger_state is None else float(np.linalg.norm(trigger_state[:, 1], axis=1).max()),
        guard_tick=guard_tick, brake_ticks=brake_ticks, handoff_tick=handoff_tick,
        solve_wall_s=solve_elapsed, complete=complete, trace_s=len(commands) * DT,
        finish_s=len(commands) * DT if complete else None,
        route_m=float(arc_lengths(states, commands, DT, 12).sum()),
        retreat_m=None if distances is None else distances.tolist(),
        retreat_count=None if distances is None else int(np.count_nonzero(distances > EPS)),
        safety=asdict(bounds), recovery=recovery_info,
        detector_checks=len(timing), detector_max_ms=max(timing), detector_median_ms=float(np.median(timing)),
    )
    folder = out / case["case"] / arm
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder / "trace.npz", states=states, jerk=commands, goals=goals,
                        dt=DT, lower=world.lower, upper=world.upper, signs=signs)
    (folder / "metrics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8")
    return result


def check_control(case, fixture):
    world = world_for(case)
    if hashlib.sha256(fixture.read_bytes()).hexdigest() != case["fixture_sha256"]:
        raise ValueError(f"Fixture differs from the registered input: {case['case']}")
    with np.load(fixture, allow_pickle=False) as file:
        initial, goals, commands = (file[key] for key in ("initial", "goals", "nominal_jerk"))
    releases = np.asarray(case["release_ticks"], dtype=int)
    signs = np.sign(goals[:, 0] - initial[:, 0, 0])
    states = rollout(initial, commands)
    bounds = verify(world, states, commands)
    progress = states[:-1, :, 1, 0] * signs
    middle = progress + DT / 2 * states[:-1, :, 2, 0] * signs
    end = states[1:, :, 1, 0] * signs
    if not bounds.certified or min(progress.min(), middle.min(), end.min()) < -EPS:
        raise ValueError(f"Invalid forward-only control: {case['case']}")
    np.testing.assert_allclose(states[-1, :, 0], goals, rtol=0, atol=EPS)
    np.testing.assert_allclose(states[-1, :, 1:], 0.0, rtol=0, atol=EPS)
    alerts = {arm: None for arm in ARMS}
    geometry_alerts = {arm: 0 for arm in ("pairs_and_four", "through_six")}
    for tick, state in enumerate(states):
        if backup(world, state) is None:
            raise ValueError(f"The control lacks a verified brake at tick {tick}")
        stall = stagnation_pair(states[:tick + 1], goals, signs, releases)
        for arm in ARMS:
            witnesses = snapshot_witnesses(world, state[:, 0, :2], goals[:, :2], signs, tick, releases, arm)
            if witnesses:
                geometry_alerts[arm] += 1
            if alerts[arm] is not None:
                continue
            if witnesses:
                alerts[arm] = {"tick": tick, "reason": "certificate", "witnesses": witnesses}
            elif stall is not None:
                alerts[arm] = {"tick": tick, "reason": "stagnation", "pair": stall}
    return {"case": case["case"], "trace_s": len(commands) * DT, "alerts": alerts,
            "geometry_alert_ticks": geometry_alerts, "verified_brake_ticks": len(states),
            "safety": asdict(bounds), "forward_only": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case")
    parser.add_argument("--arm", choices=ARMS)
    parser.add_argument("--skip-controls", action="store_true")
    args = parser.parse_args()
    raw = args.registry.read_bytes()
    registry = json.loads(raw)
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for case in registry["crowded"]:
        if args.case is not None and case["case"] != args.case:
            continue
        for arm in ARMS if args.arm is None else (args.arm,):
            row = run_case(case, arm, args.out)
            rows.append(row)
            print(row["case"], arm, row["trigger"] and row["trigger"]["reason"],
                  row["trigger"] and row["trigger"]["tick"], row["complete"], row["finish_s"], flush=True)
    controls = []
    if not args.skip_controls and args.case is None and args.arm is None:
        for case in registry["controls"]:
            row = check_control(case, args.registry.parent / case["fixture"])
            print(row["case"], "controls", row["alerts"], flush=True)
            controls.append(row)
    summary = {"registry_sha256": hashlib.sha256(raw).hexdigest(), "trial_count": len(rows),
               "rows": rows, "controls": controls}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8")
    fields = ("case", "arm", "trigger_s", "reason", "group_size", "guard_s", "handoff_s", "complete",
              "finish_s", "solve_wall_s", "route_m", "retreat_count", "pair_lower_m", "wall_lower_m", "detector_max_ms")
    with (args.out / "matched.csv").open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        for r in rows:
            trigger = r["trigger"]
            writer.writerow(dict(
                case=r["case"], arm=r["arm"], trigger_s=None if trigger is None else trigger["tick"] * DT,
                reason=None if trigger is None else trigger["reason"], group_size=None if trigger is None else max(
                    (len(w["aircraft"]) for w in trigger["witnesses"]), default=None),
                guard_s=None if r["guard_tick"] is None else r["guard_tick"] * DT,
                handoff_s=None if r["handoff_tick"] is None else r["handoff_tick"] * DT,
                complete=r["complete"], finish_s=r["finish_s"], solve_wall_s=r["solve_wall_s"], route_m=r["route_m"],
                retreat_count=r["retreat_count"], pair_lower_m=r["safety"]["pair_lower_m"],
                wall_lower_m=r["safety"]["wall_lower_m"], detector_max_ms=r["detector_max_ms"],
            ))


if __name__ == "__main__":
    main()
