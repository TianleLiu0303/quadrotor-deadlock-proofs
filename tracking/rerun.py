"""Reintegrate the two Section V-D offset flights on the nonlinear plant."""

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from certificates.motion import certify_constant_jerk
from .run_tracking import Execution, Model, norm

DATA = Path(__file__).resolve().with_name("reference")
MAP_SHA256 = "176a12f052916e3ab9e576a82365c8c36b56dca213378a29268dc52199415d8e"
FLIGHTS = {
    "original": "bc209479506d95ac6996f419240f6c8051e56a1cbdd5caffea7f04f2e88e9b67",
    "upper_out": "e6df4eaa12eebbfabd2769d56bd69eb479d2cb1afde4de229ef672e810ad5f03",
}
LIMITS = dict(
    dt_s=0.075,
    altitude_m=0.5,
    speed_mps=0.72,
    acceleration_mps2=2.08,
    jerk_mps3=8.0,
    radius_m=0.1,
    separation_m=0.27,
)
TUBE_M = 0.005
ATOL = 1e-9
MESH_DELTA = "mesh_common_nodes_max_position_difference_m"


def checked_npz(name, digest):
    path = DATA / f"{name}.npz"
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path.name}")
    return np.load(path, allow_pickle=False)


def check_reference(flight):
    """Bound the input cubics independently of the nonlinear simulation."""
    # Subdivision tightens the rectangular hulls near corners. Retain the
    # original knots so the recursion check also covers the joins.
    parts = 4
    dt = flight.dt / parts
    times = np.arange(len(flight.jerk) * parts + 1) * dt
    p, v, a, _ = flight.reference(times)
    states = np.stack((p, v, a), axis=2)
    states[::parts] = flight.states
    return certify_constant_jerk(
        states,
        np.repeat(flight.jerk, parts, axis=0),
        dt,
        workspace_lower=flight.lower,
        workspace_upper=flight.upper,
        obstacles=flight.boxes,
        wall_clearance=LIMITS["radius_m"] + TUBE_M,
        pair_clearance=LIMITS["separation_m"] + 2 * TUBE_M,
        speed_limit=LIMITS["speed_mps"],
        acceleration_limit=LIMITS["acceleration_mps2"],
        jerk_limit=LIMITS["jerk_mps3"],
    )


def simulate(case, model, output, quick):
    with checked_npz(case, FLIGHTS[case]) as source, checked_npz("map", MAP_SHA256) as world:
        flight = Execution(source, world, model)
        np.testing.assert_allclose(flight.states[0, :, 0, :2], source["starts"], atol=1e-10, rtol=0)
    if flight.fleet != 4 or flight.dt != LIMITS["dt_s"]:
        raise ValueError(f"Unexpected reference dimensions for {case}")
    bounds = check_reference(flight)
    clearance = dict(
        minimum_wall_bound_m=bounds.wall_lower_m, minimum_separation_bound_m=bounds.pair_lower_m
    )
    result = dict(
        case=case,
        source_reference_sha256=FLIGHTS[case],
        n=flight.fleet,
        reference_bounds=asdict(bounds),
        trace={},
    )
    for subdivisions in (1,) if quick else (1, 2):
        time, refs, state, clipped = flight.integrate(subdivisions)
        metrics = flight.evaluate(time, refs, state, clipped, LIMITS, clearance)
        result["trace"][str(subdivisions)] = metrics
        print(
            f"{case}, {1000 * metrics['integration_step_s']:g} ms, "
            f"peak error {1000 * metrics['max_tracking_error_m']:.9f} mm",
            flush=True,
        )
        if subdivisions == 1:
            coarse = state[:, :, :3].copy()
        else:
            result[MESH_DELTA] = float(norm(coarse - state[::2, :, :3]).max())
    # Save the finest mesh actually run, including the time axis and reference.
    np.savez_compressed(
        output / f"{case}_tracking.npz",
        time=time,
        state=state,
        positions_ref=refs[0],
        walls=flight.boxes,
        lower=flight.lower,
        upper=flight.upper,
    )
    return result


def compare(results):
    expected = json.loads((DATA / "expected.json").read_text(encoding="utf-8"))
    mismatches = []
    for result in results:
        case = result["case"]
        archived = expected[case]
        for mesh, metrics in result["trace"].items():
            for field, target in archived[mesh].items():
                value = metrics[field]
                if not math.isclose(value, target, abs_tol=ATOL, rel_tol=0):
                    mismatches.append(
                        dict(case=case, mesh=mesh, field=field, local=value, archived=target)
                    )
        if MESH_DELTA in result and not math.isclose(
            result[MESH_DELTA], archived[MESH_DELTA], abs_tol=ATOL, rel_tol=0
        ):
            mismatches.append(
                dict(
                    case=case, field=MESH_DELTA, local=result[MESH_DELTA], archived=archived[MESH_DELTA]
                )
            )
    return dict(deterministic_match=not mismatches, absolute_tolerance=ATOL, mismatches=mismatches)


def run(output, quick=False):
    output = Path(output).resolve()
    if output.is_relative_to(DATA):
        raise ValueError("Choose an output directory outside tracking/reference")
    output.mkdir(parents=True, exist_ok=True)
    model = Model()
    cases = ("original",) if quick else FLIGHTS
    results = [simulate(case, model, output, quick) for case in cases]
    comparison = compare(results)
    meshes = [m for result in results for m in result["trace"].values()]
    peak_mm = 1000 * max(m["max_tracking_error_m"] for m in meshes)
    checks = all(r["reference_bounds"]["certified"] for r in results) and all(
        m["sampled_clearance_pass"]
        and m["sampled_error_within_trial_tube"]
        and m["sampled_goals_reached"] == 4
        for m in meshes
    )
    report = dict(
        quick=quick,
        model=asdict(model),
        limits=LIMITS,
        source_map_sha256=MAP_SHA256,
        results=results,
        max_tracking_error_mm=peak_mm,
        comparison=comparison,
        ok=checks and peak_mm <= 1.14 and comparison["deterministic_match"],
    )
    (output / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"Peak sampled error {peak_mm:.9f} mm. Checks {'passed' if report['ok'] else 'failed'}.")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", required=True, type=Path, help="Directory for traces and summary.json"
    )
    parser.add_argument(
        "--quick", action="store_true", help="Only run original with a 5 ms integration step"
    )
    args = parser.parse_args()
    return 0 if run(args.output, args.quick)["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
