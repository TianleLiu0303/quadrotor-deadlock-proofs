"""Audit fresh plans independently, then vary only the dispatch clock."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from statistics import fmean

from .run import initialize, inputs, trials, METHODS


def read(path):
    return json.loads(path.read_bytes())


def measure(flight, ref_peak, lower):
    coarse, fine = flight["main"], flight["fine"]
    metrics = dict(
        safe=coarse["safe_finish"] and fine["safe_finish"],
        exchange_s=coarse["recovery_s"],
        arrival_s=coarse["finish_s"],
        fine_arrival_s=fine["finish_s"],
        length_m=coarse["length_m"],
        D_mm=max(fine["physical_mm"]),
        gap_mm=None if ref_peak is None else ref_peak - lower / 1000,
        **{f"d{i + 1}_mm": x for i, x in enumerate(fine["physical_mm"])},
    )
    for field, key, op in (
        ("pair_m", "pair_m", min),
        ("wall_m", "wall_m", min),
        ("track_mm", "track_mm", max),
        ("speed_m_s", "peak_v", max),
        ("accel_m_s2", "peak_a", max),
    ):
        metrics[field] = op(coarse[key], fine[key])
    return metrics


def aggregate(rows, mode):
    results = {}
    for method in METHODS.values():
        both = [r for r in rows if r["method"] == method]
        safe = [r for r in both if r[mode]["safe"]]
        first = sum(
            all(r["first"] and r[mode]["safe"] for r in both if r["case"] == case)
            for case in {r["case"] for r in both}
        )

        def average(key, panel):
            values = [r[mode][key] for r in panel]
            return fmean(values) if values and None not in values else None

        subset = [r for r in safe if r["physical"]]
        results[method] = dict(
            safe=len(safe),
            first=first,
            trials=len(both),
            T12_s=average("arrival_s", subset),
            rounds12=fmean(r["rounds"] for r in subset) if subset else None,
            **{k: average(k, safe) for k in ("D_mm", "gap_mm", "exchange_s", "arrival_s", "length_m")},
        )
    return results


def table_line(m):
    digits = dict(first=0, D_mm=2, gap_mm=2, exchange_s=3, arrival_s=3, T12_s=3, length_m=3)
    return " ".join(f"{m[k]:.{n}f}" if m[k] is not None else "-" for k, n in digits.items())


def paired_savings(rows, mode):
    """Pair by start and order. Exclude incomplete pairs and report the denominator."""
    flights = {(r["case"], r["rep"], r["method"]): r[mode] for r in rows}
    result = {}
    for cohort in ("all", "obstructed"):
        for baseline in ("Plain", "Scan"):
            differences = []
            for r in rows:
                if r["method"] != "Prune" or (cohort == "obstructed" and not r["physical"]):
                    continue
                other = flights[r["case"], r["rep"], baseline]
                if other["safe"] and r[mode]["safe"]:
                    differences.append(other["arrival_s"] - r[mode]["arrival_s"])
            result[f"{cohort}_vs_{baseline}"] = dict(
                observations=len(differences), mean_s=fmean(differences) if differences else None
            )
    return result


def audit(out):
    prev = read(out / "environment.json")
    quick = prev["quick"]
    protocol = inputs()
    env = initialize(out)
    if any(env[k] != prev[k] for k in env):
        raise ValueError("Use the same environment and frozen inputs as the fresh solve.")
    import numpy as np
    from .solver import score
    from evidence.pruning import verify as audit_ref

    with (audit_ref.HERE / "runs.csv").open(newline="", encoding="ascii") as source:
        archive = {(r["case"], int(r["rep"]), r["method"]): r for r in csv.DictReader(source)}
    with np.load(audit_ref.HERE / "plans.npz", allow_pickle=False) as data:
        frozen, original_bounds = data["inputs"], data["lambda_um"]
    rows, problems, checked, cache = [], [], {}, {}
    for rep, name, arms in trials(protocol, quick):
        case = protocol["cases"][name]
        base = out / "trials" / name
        idx = audit_ref.CASES.index(name)
        with np.load(base / "ingress.npz", allow_pickle=False) as src:
            state, z, q, u = (src[k] for k in ("state", "z", "q", "u"))
        park, goal = q[-1, :, 0, :2], np.array(case["goals"])
        sensor = z[:, :2]
        actual = state[:, :2]
        error = float(np.max(abs(np.array([actual, sensor, park, goal]) - frozen[idx])))
        if error > 1e-9:
            problems.append(f"{name}/{rep}: stop differs by {error:g} m")
        physical = bool(audit_ref.certify(actual, goal) > 0)
        lower = (read(base / f"{rep}_Prune" / "record.json").get("origin") or {}).get("um")
        if lower is None or lower != original_bounds[idx]:
            problems.append(f"{name}/{rep}: lower bound {lower}, expected {original_bounds[idx]}")
        if lower is None:
            lower = 0
        audit_ref.certify(sensor, goal, lower)
        for arm in arms:
            method = METHODS[arm]
            old = archive[name, rep, method]
            ident = f"{name}/{rep}/{method}"
            folder = base / f"{rep}_{method}"
            rec = read(folder / "record.json")
            log = read(folder / "messages.json")
            live = read(folder / "flight.json")
            with np.load(folder / "plan.npz", allow_pickle=False) as plan:
                jerk, cp = plan["jerk"], plan["cp"]
            h, c = (sha256(x.tobytes()).hexdigest() for x in (jerk, cp))
            assert rec["control"] == h
            agents = log.get("agents", [])
            caps = [t["proposal"]["um"] for t in agents[0]["trials"]] if agents else []
            seq = "/".join(map(str, caps))
            success = rec["status"] == "dispatch"
            if success:
                assert len(agents) == 6 and len({x["pid"] for x in agents}) == 6
                assert rec["ticks"] * 0.075 <= 8.5
                assert all(a["chosen"]["digest"] == c for a in agents)
                assert all([t["proposal"]["um"] for t in a["trials"]] == caps for a in agents)
                if arm in ("prune", "bound"):
                    assert rec["origin"]["um"] == lower
            if seq != old["caps_um"] or int(old["rounds"]) != rec["rounds"]:
                problems.append(f"{ident}: cap sequence or iteration count differs")
            if rec["ticks"] != int(np.ceil(rec["compute"] / 0.075)):
                problems.append(f"{ident}: wait does not include measured solve time")
            peak = None
            if success and caps and caps[-1] is not None:
                key = name, h, c, caps[-1]
                if key not in checked:
                    checked[key] = audit_ref.reference(park, sensor, goal, jerk, cp, caps[-1])
                peak = checked[key]
                assert lower / 1000 - 1e-4 <= peak <= caps[-1] / 1000 + 1e-4
            # This is a separate sensitivity calculation after the timed experiment.
            # Only the wait is supplied by the archive. The two grids use the NEW command.
            ticks = int(old["ticks"])
            key = name, h, ticks
            if success and rec["ticks"] != ticks:
                if key not in cache:
                    cache[key] = {
                        label: score.assess(case, q, u, state, jerk, dict(rec, ticks=ticks), sub)[0]
                        for label, sub in (("main", 2), ("fine", 4))
                    }
                replay = cache[key]
            else:
                replay = live
            main, matched = [measure(f, peak, lower) for f in (live, replay)]
            if not (main["safe"] and matched["safe"]):
                problems.append(f"{ident}: flight failed ({rec['status']})")
            diff = {
                k: abs(matched[k] - float(old[k]))
                for k in matched
                if k in old and matched[k] is not None
            }
            exact = h == old["jerk_sha256"] and c == old["spline_sha256"]
            if exact and max(diff.values(), default=0) > 1e-7:
                problems.append(f"{ident}: archive clock flight differs with identical controls")
            rows.append(
                dict(
                    case=name,
                    method=method,
                    rep=rep,
                    status=rec["status"],
                    lower_um=lower,
                    physical=physical,
                    first=len(caps) == 1 and success,
                    rounds=rec["rounds"],
                    caps_um=seq,
                    compute_s=rec["compute"],
                    ticks=rec["ticks"],
                    archived_ticks=ticks,
                    jerk_sha256=h,
                    spline_sha256=c,
                    controls_match=exact,
                    fresh=main,
                    matched=matched,
                    abs_difference=diff,
                )
            )
        common = {r["jerk_sha256"] for r in rows[-4:] if r["method"] != "Guide"}
        if len(common) != 1:
            problems.append(f"{name}/{rep}: Plain, Scan and Prune commands differ")

    assert len(rows) == read(out / "completed.json")["trials"] == (16 if quick else 384)
    metrics = aggregate(rows, "fresh")
    replay = aggregate(rows, "matched")
    expected = audit_ref.EXPECTED if not quick else {}
    keys = {k for r in rows for k in r["abs_difference"]}
    summary = dict(
        ok=not problems,
        quick=quick,
        trial_count=len(rows),
        safe_finishes=sum(r["fresh"]["safe"] for r in rows),
        problems=problems,
        metrics=metrics,
        matched=replay,
        environment=prev,
        checked_plans=len(checked),
        prune_savings={mode: paired_savings(rows, mode) for mode in ("fresh", "matched")},
        physical_cases=len({r["case"] for r in rows if r["physical"]}),
        positive_bounds=len({r["case"] for r in rows if r["lower_um"] > 0}),
        comparison=dict(
            identical_controls=sum(r["controls_match"] for r in rows),
            same_ticks=sum(r["ticks"] == r["archived_ticks"] for r in rows),
            max_abs_difference={
                k: max(r["abs_difference"].get(k, 0) for r in rows) for k in sorted(keys)
            },
            paper_table=expected,
            matched_table_equal=None
            if quick
            else all(table_line(replay[m]) == expected[m] for m in expected),
        ),
    )
    for name, obj in (("summary", summary), ("comparison", rows)):
        (out / f"{name}.json").write_text(
            json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
    lines = [
        "# Table III check" + (" (subset)" if quick else ""),
        "",
        f"{summary['safe_finishes']}/{len(rows)} safe flights on both meshes. "
        f"{summary['comparison']['identical_controls']} exact control pairs, "
        f"{summary['comparison']['same_ticks']} identical dispatch ticks.",
        "",
        "| Method | Clock | First | D (mm) | Gap (mm) | Exchange (s) | Finish (s) | "
        "Obstructed (s) | Length (m) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for method in METHODS.values():
        for clock, line in (
            ("Local", table_line(metrics[method])),
            ("Matched delay", table_line(replay[method])),
            ("Paper", expected.get(method)),
        ):
            if line is not None:
                lines.append(f"| {method} | {clock} | " + " | ".join(line.split()) + " |")
    lines.extend(
        [
            "",
            "First counts starts successful on the first trial in both orders. "
            "Means use successful flights. Matched delay uses the new controls with "
            "the recorded wait. See comparison.json for every run.",
            "",
        ]
    )
    for mode, gains in summary["prune_savings"].items():
        for label, gain in gains.items():
            if gain["observations"]:
                lines.append(
                    f"- Prune ({mode}, {label.replace('_', ' ')}) saves "
                    f"{gain['mean_s']:.3f} s across {gain['observations']} paired observations."
                )
    lines.extend("- " + note for note in problems)
    print("\n".join(lines[:19]), flush=True)
    (out / "results.md").write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    if summary["comparison"]["matched_table_equal"] is False:
        print("NOTICE: matched-clock aggregates differ. See summary.json and comparison.json.")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raise SystemExit(0 if audit(args.output)["ok"] else 1)
