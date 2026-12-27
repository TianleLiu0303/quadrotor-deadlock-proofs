# Figure 4. Detecting necessary retreat on approach

Each of the 12 layouts sends three aircraft from each side of a rectangular passage.
The three policies share nominal controls, the braking guard, a recovery solver,
and its 8.5 s budget. All use a 75 ms time step. The geometric tests use a zero
retreat allowance. One uses pair exchange and two-on-two packing, and the other
also checks three-on-three packing. All use the same stagnation fallback.

## Run the closed loop from the registered starts

From the repository root, install the dependencies and choose a fresh output
directory. The first command after installation runs all three policies on
`crowded_210_1`. The last runs all 12 layouts and 36 trials.

```sh
python -m pip install -r requirements.txt
python -m experiments.six_aircraft.rerun --output build/fig4-quick --quick
python -m experiments.six_aircraft.rerun --output build/fig4
```

The [runner](rerun.py) builds the nominal motion from [frozen.json](frozen.json),
executes the braking guard and detector, and searches for a verified recovery
once the detector has fired and the aircraft have stopped. It writes a fresh
`trace.npz` and `metrics.json` for each trial. It reads the archived metrics
only after simulation, comparing the same layouts in each run.

The full panel should give 0, 0 and 12 geometric certificates for
`stagnation`, `pairs_and_four` and `through_six`, with 12 safe finishes each.
The paired saving measures how much earlier `through_six` finishes than
`pairs_and_four` on the same layout. The published median is **0.4875 s**
across 12 layouts. The first layout alone has a recorded saving of 0.525 s.

Preparation takes `ceil(solve_wall_s / 0.075)` hold ticks. The reported
savings include these local holds and can vary with machine load. For the
deterministic comparison, the runner removes only these holds from dispatch
and finish times, excludes wall-clock measurements and compares floating
point metrics within an absolute tolerance of 10⁻⁸. Brake and stagnation
ticks remain in the comparison.

`summary.json` contains the new rows, policy counts, paired savings in ticks,
failures, and the comparison with the selected archived trials. An incomplete
pair leaves the median unset. A failed trial or a mismatch in the deterministic
metrics gives a nonzero exit status. A change in preparation time alone is allowed.

## Check the published results

To audit the archived trajectories, run this command from the repository root.

```sh
python -m experiments.six_aircraft.verify
```

The command recomputes each first trigger from the stored motion. At a decision
tick, each released aircraft considers neighbors within 1.10 m and evaluates
the geometric certificates. A witness requires agreement by every member.
The runner checks on entering a committed brake and after its execution.
The audit re-integrates the logged jerk commands, checks the continuous-time
clearance and input bounds and verifies stable arrival. It reports the paired
finish saving per layout from the number of executed commands, including holds
for measured recovery preparation. The median difference is 0.4875 s.

The three policies give the same total team path length within each layout
(agreement within 10⁻⁸ m). The recorded berth position differs in nine of
the 12 layouts. The [separate Table III experiment](../../evidence/pruning/)
checks equality of the reference controls for Plain, Scan and Prune.

- [Fixed inputs](frozen.json) give starts, goals, release ticks, approach speeds and map bounds.
- [Recorded per-layout results](matched/matched.csv) give all 36 completions, safety bounds, timings and trajectory lengths. Each run in [matched](matched/) contains its own metrics and executed trajectory.
- [Detector](../../certificates/straight_passage.py) and [supervisor](run_panel.py) implement the two geometric policies and fallback. [Recovery](strip_recovery.py) is shared by the three policies.

## Additional checks

The lower-level simulator also writes `matched.csv`. Run it without
`--skip-controls` to include the four forward-only control replays.

```sh
python -m experiments.six_aircraft.run_panel experiments/six_aircraft/frozen.json figure4_rerun --skip-controls
```

The following command checks the four-aircraft subsets at the 12 archived triggers.

```sh
python -m experiments.six_aircraft.controls.check_matched_subsets experiments/six_aircraft/frozen.json experiments/six_aircraft/matched subset_checks.json
```
