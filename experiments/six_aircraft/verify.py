"""Recompute the Fig. 4 triggers on the archived simulation trajectories."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
from statistics import median

import numpy as np

from .audit_panel import audit
from .run_panel import ARMS, DT, setup_approach, snapshot_witnesses, stagnation_pair, world_for


HERE = Path(__file__).resolve().parent


def first_trigger(case, arm, states, record):
    world = world_for(case)
    initial, goals, _, releases = setup_approach(case)
    np.testing.assert_allclose(states[0], initial, rtol=0, atol=1e-10)
    signs = np.sign(goals[:, 0] - initial[:, 0, 0])
    guard_tick = record["guard_tick"]
    # The registered simulator applies an accepted brake in a single block.
    # Observers sample at its endpoints and resume periodic checks during hold.
    for tick, state in enumerate(states):
        if guard_tick is not None and guard_tick < tick < guard_tick + record["brake_ticks"]:
            continue
        groups = snapshot_witnesses(world, state[:, 0, :2], goals[:, :2], signs, tick, releases, arm)
        if groups:
            return dict(reason="certificate", tick=tick, witnesses=groups)
        stalled = stagnation_pair(states[:tick + 1], goals, signs, releases)
        if stalled is not None:
            return dict(reason="stagnation", tick=tick, witnesses=[], pair=stalled)
    raise AssertionError(f"Missing trigger for {case['case']} under {arm}")


def verify():
    if not __debug__:
        raise SystemExit("Run without -O to enable the replay checks.")
    results = {}

    def check_trigger(case, arm, states, record):
        trigger = first_trigger(case, arm, states, record)
        stored = record["trigger"]
        for key in ("reason", "tick", "pair"):
            assert trigger.get(key) == stored.get(key)
        for key in ("aircraft", "axis", "verifiers"):
            assert [w[key] for w in trigger["witnesses"]] == [w[key] for w in stored["witnesses"]]
        runs = results.setdefault(case["case"], {})
        runs[arm] = (int(trigger["reason"] == "certificate"), len(states)-1)

    figures = audit(HERE / "frozen.json", HERE / "matched",
                    HERE / "controls/fixtures/matched_subset_summary.json", on_trace=check_trigger)
    tick_savings = []
    print("layout          certified (up to 4 / up to 6)   finish saving (s)")
    for name, runs in results.items():
        four, ticks4 = runs["pairs_and_four"]
        six, ticks6 = runs["through_six"]
        saving_ticks = ticks4 - ticks6
        tick_savings.append(saving_ticks)
        print(f"{name:<18} {four} / {six:<18} {saving_ticks*DT:.3f}")
    for arm in ARMS:
        row = figures["policies"][arm]
        print(f"{arm}: {row['certified']}/12 certified, {row['safe_finishes']}/12 safe finishes")
    # Calculate the median in ticks first to avoid decimal half-tie drift.
    ticks = median(tick_savings)
    seconds = Decimal(str(ticks)) * Decimal(str(DT))
    rounded = seconds.quantize(Decimal(".001"), rounding=ROUND_HALF_UP)
    print(f"Paired median finish saving: {ticks:g} ticks = {seconds} s ({rounded} s rounded).")
    assert np.isclose(ticks * DT, figures["paired_savings"]["pairs_and_four"]["finish_s"][1])
    return figures


if __name__ == "__main__":
    verify()
