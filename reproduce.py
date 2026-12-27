"""Check the CertDAR archives and recompute the selected experiments in sequence."""

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter


ROOT = Path(__file__).resolve().parent
GROUPS = ("archive", "fig4", "tracking", "paired")
ARCHIVES = {
    "fig2": "verify_six_vs_four.py",
    "identifiability": "evidence/identifiability/verify.py",
    "pruning": "evidence/pruning/verify.py",
}
MODULES = {
    "fig4": "experiments.six_aircraft.rerun",
    "tracking": "tracking.rerun",
    "paired": "experiments.paired.run",
}
THREAD_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
)


def execute(name, arguments, output, env):
    command = [sys.executable, "-B", *arguments]
    log = output / "logs" / f"{name}.log"
    print(f"Running {name}  ({log.relative_to(output)})", flush=True)
    start = perf_counter()
    with log.open("xb") as stream:
        try:
            proc = subprocess.run(command, cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
            code = proc.returncode
        except OSError as error:
            stream.write(str(error).encode("utf-8"))
            code = None
    return dict(
        command=command,
        returncode=code,
        ok=code == 0,
        seconds=round(perf_counter() - start, 3),
        log=log.relative_to(output).as_posix(),
        stdout=log.read_text(encoding="utf-8", errors="replace"),
    )


def collect(group, output, step):
    """Use each experiment's own verdict in addition to its process exit code."""
    try:
        data = json.loads((output / group / "summary.json").read_text(encoding="utf-8"))
        step["ok"] = step["ok"] and data["ok"] is True
        if group == "fig4":
            step["results"] = {
                k: data[k] for k in ("trial_count", "policies", "paired_median_finish_saving_s")
            }
            return f"{data['trial_count']} trials, paired median saving {data['paired_median_finish_saving_s']} s"
        if group == "tracking":
            peak = data["max_tracking_error_mm"]
            step["results"] = dict(max_tracking_error_mm=peak)
            return f"peak tracking error {peak:.6f} mm"
        step["results"] = {
            k: data[k]
            for k in ("trial_count", "safe_finishes", "metrics", "comparison", "prune_savings")
        }
        match = data["comparison"]
        table = {True: "yes", False: "NO", None: "subset"}[match["matched_table_equal"]]
        return (
            f"{data['safe_finishes']}/{data['trial_count']} safe flights, "
            f"{match['identical_controls']} exact control pairs, "
            f"Table III matches at recorded delays = {table}. See paired/results.md"
        )
    except (OSError, ValueError, TypeError, KeyError) as error:
        step.update(ok=False, error=str(error))
        return f"could not read {group}/summary.json"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="Use a short subset of each experiment")
    parser.add_argument(
        "--only", nargs="+", choices=GROUPS, default=GROUPS, help="Run only these groups"
    )
    parser.add_argument(
        "--output", type=Path, help="New or empty directory (default build/<UTC timestamp>)"
    )
    args = parser.parse_args()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = (args.output or ROOT / "build" / stamp).resolve()
    try:
        output.mkdir(parents=True, exist_ok=True)
        if any(output.iterdir()):
            parser.error(f"Choose a new or empty output directory. Found existing files in {output}")
        (output / "logs").mkdir()
    except OSError as error:
        parser.error(str(error))

    env = os.environ.copy()
    env.update({key: "1" for key in THREAD_VARS})
    env.update(PYTHONUNBUFFERED="1", PYTHONIOENCODING="utf-8", PYTHONOPTIMIZE="0")
    groups = [group for group in GROUPS if group in args.only]
    report = dict(quick=args.quick, groups=groups, steps={}, ok=False)
    summary = output / "summary.json"
    print(f"Output directory  {output}", flush=True)

    def run_step(name, arguments, result_group=None):
        step = execute(name, arguments, output, env)
        detail = collect(result_group, output, step) if result_group else ""
        report["steps"][name] = step
        summary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        status = "PASS" if step["ok"] else "FAIL"
        print(f"{status}  {name}  {step['seconds']:.2f} s  {detail}".rstrip(), flush=True)
        if not step["ok"]:
            print(step.get("error", step["stdout"][-1400:]), file=sys.stderr, flush=True)
        return step["ok"]

    if "archive" in groups:
        for name, script in ARCHIVES.items():
            run_step(f"archive_{name}", [script])
        run_step("archive_fig3", ["-m", "examples.replay"])
    for group, module in MODULES.items():
        if group not in groups:
            continue
        destination = ["--output", str(output / group)]
        args_run = ["-m", module, *destination] + (["--quick"] if args.quick else [])
        if group == "paired":
            if run_step("paired_run", args_run):
                run_step("paired_compare", ["-m", "experiments.paired.compare", *destination], group)
            else:
                print("Skipping paired comparison because the solver run failed.", flush=True)
        else:
            run_step(group, args_run, group)
    report["ok"] = all(step["ok"] for step in report["steps"].values())
    summary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{'PASS' if report['ok'] else 'FAIL'}  {summary}")
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
