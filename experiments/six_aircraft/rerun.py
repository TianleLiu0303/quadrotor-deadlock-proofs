"""Run the Fig. 4 closed loop from the registered starts and compare with the archive."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median

from .run_panel import ARMS, DT, EPS, RECOVERY_BUDGET_S, run_case


HERE = Path(__file__).resolve().parent


def aggregate(rows, names):
    policies = {}
    for arm in ARMS:
        trials = [r for r in rows if r["arm"] == arm]
        policies[arm] = dict(
            certified=sum((r["trigger"] or {}).get("reason") == "certificate" for r in trials),
            safe_finishes=sum(r["complete"] and r["safety"]["certified"] for r in trials),
        )
    # Compute paired differences in integer ticks before taking the median.
    finish = {(r["case"], r["arm"]): round(r["finish_s"] / DT) for r in rows if r["complete"]}
    savings = {
        name: finish[name, "pairs_and_four"] - finish[name, "through_six"]
        for name in names
        if (name, "pairs_and_four") in finish and (name, "through_six") in finish
    }
    saving = median(savings.values()) * DT if len(savings) == len(names) else None
    return dict(
        policies=policies, paired_finish_saving_ticks=savings, paired_median_finish_saving_s=saving
    )


def hold_ticks(row):
    return math.ceil(row["solve_wall_s"] / DT) if row["handoff_tick"] is not None else 0


def fixed_metrics(row):
    """Remove measured preparation holds only, keeping brake and stagnation ticks."""
    fixed = dict(row)
    for key in ("solve_wall_s", "detector_max_ms", "detector_median_ms"):
        del fixed[key]
    fixed["recovery"] = {k: v for k, v in row["recovery"].items() if k != "wall_s"}
    holds = hold_ticks(row)
    if fixed["handoff_tick"] is not None:
        fixed["handoff_tick"] -= holds
    for key in ("trace_s", "finish_s"):
        if fixed[key] is not None:
            fixed[key] -= holds * DT
    return fixed


def agrees(actual, expected):
    if isinstance(expected, dict):
        return (
            isinstance(actual, dict)
            and actual.keys() == expected.keys()
            and all(agrees(actual[k], v) for k, v in expected.items())
        )
    if isinstance(expected, list):
        return (
            isinstance(actual, (list, tuple))
            and len(actual) == len(expected)
            and all(agrees(a, e) for a, e in zip(actual, expected))
        )
    if isinstance(expected, float):
        return isinstance(actual, (float, int)) and math.isclose(
            actual, expected, abs_tol=EPS, rel_tol=0
        )
    return actual == expected


def compare(rows, names, digest):
    archived = json.loads((HERE / "matched" / "summary.json").read_text(encoding="utf8"))
    if archived["registry_sha256"] != digest:
        raise ValueError("The input registry differs from the published registry")
    reference = {(r["case"], r["arm"]): r for r in archived["rows"]}
    selected = [reference[name, arm] for name in names for arm in ARMS]
    mismatches, timing = [], []
    for row in rows:
        name, arm = row["case"], row["arm"]
        ref = reference[name, arm]
        local, expected = fixed_metrics(row), fixed_metrics(ref)
        fields = [k for k in expected if not agrees(local[k], expected[k])]
        if fields:
            mismatches.append(dict(case=name, arm=arm, fields=fields))
        timing.append(
            dict(
                case=name,
                arm=arm,
                local_hold_ticks=hold_ticks(row),
                archived_hold_ticks=hold_ticks(ref),
                archived_finish_s=ref["finish_s"],
            )
        )
    return dict(
        archived=aggregate(selected, names),
        mismatches=mismatches,
        timing=timing,
        deterministic_match=not mismatches and len(rows) == len(selected),
    )


def run(output: Path, quick=False) -> dict:
    output = Path(output).resolve()
    if output.is_relative_to(HERE / "matched"):
        raise ValueError("Choose an output directory outside the published archive")
    output.mkdir(parents=True, exist_ok=True)
    raw = (HERE / "frozen.json").read_bytes()
    registry = json.loads(raw)
    if registry["dt_s"] != DT or registry["recovery_budget_s"] != RECOVERY_BUDGET_S:
        raise ValueError("Simulator timing differs from the registry")
    cases = registry["crowded"][:1] if quick else registry["crowded"]
    names = [case["case"] for case in cases]
    rows, failures = [], []
    for case in cases:
        for arm in ARMS:
            try:
                row = run_case(case, arm, output)
            except Exception as exc:
                error = f"{type(exc).__name__}: {exc}"
                failures.append(dict(case=case["case"], arm=arm, error=error))
                print(case["case"], arm, error, flush=True)
                continue
            rows.append(row)
            if not row["complete"]:
                failures.append(
                    dict(
                        case=case["case"],
                        arm=arm,
                        error="Incomplete flight",
                        recovery_status=row["recovery"].get("status"),
                    )
                )
            trigger = row["trigger"] or {}
            print(
                case["case"],
                arm,
                trigger.get("reason"),
                trigger.get("tick"),
                f"finish={row['finish_s']:.3f} s" if row["complete"] else "INCOMPLETE",
                flush=True,
            )

    # Only now read published results. No archived trajectories enter the simulation.
    digest = hashlib.sha256(raw).hexdigest()
    report = dict(
        quick=quick,
        registry_sha256=digest,
        dt_s=DT,
        recovery_budget_s=RECOVERY_BUDGET_S,
        layouts=len(names),
        trial_count=len(names) * len(ARMS),
        rows=rows,
        failures=failures,
        **aggregate(rows, names),
    )
    try:
        comparison = compare(rows, names, digest)
    except (OSError, ValueError, KeyError) as exc:
        comparison = dict(deterministic_match=False, error=str(exc))
        print("Archive comparison failed:", exc)
    else:
        archived = comparison["archived"]
        print(f"Fig. 4 ({len(names)} {'layout' if quick else 'layouts'}), local / archived:")
        for arm in ARMS:
            local, ref = report["policies"][arm], archived["policies"][arm]
            print(
                f"{arm}: certificates {local['certified']} / {ref['certified']}, "
                f"safe finishes {local['safe_finishes']} / {ref['safe_finishes']}"
            )
        changed = sum(t["local_hold_ticks"] != t["archived_hold_ticks"] for t in comparison["timing"])
        print(f"Measured preparation holds changed in {changed} of {len(rows)} recorded runs.")
        print(
            "Paired median finish saving including holds (s):",
            report["paired_median_finish_saving_s"],
            "/",
            archived["paired_median_finish_saving_s"],
        )
        print("Agreement after removing measured holds:", comparison["deterministic_match"])
        for item in comparison["mismatches"]:
            print(item["case"], item["arm"], "differences:", ", ".join(item["fields"]))
    report.update(comparison=comparison, ok=not failures and comparison["deterministic_match"])
    (output / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, required=True, help="Directory for new traces and summary.json"
    )
    parser.add_argument(
        "--quick", action="store_true", help="Run all three policies on the first layout only"
    )
    args = parser.parse_args()
    return 0 if run(args.output, args.quick)["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
