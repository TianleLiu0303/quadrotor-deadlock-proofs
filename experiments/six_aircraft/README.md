# Figure 4. Detecting necessary retreat on approach

Each of the 12 layouts sends three aircraft from each side of a rectangular passage.
The three policies share nominal controls, the braking guard, a recovery solver,
and its 8.5 s budget. All use a 75 ms time step. The geometric tests use a zero
retreat allowance. One uses pair exchange and two-on-two packing, and the other
also checks three-on-three packing. All use the same stagnation fallback.

## Check the published results

From the repository root, install the dependencies and run:

```sh
python -m pip install -r requirements.txt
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

## Run the simulator from the registered starts

Use a fresh output directory. Run the 36 crowded approaches with:

```sh
python -m experiments.six_aircraft.run_panel experiments/six_aircraft/frozen.json figure4_rerun --skip-controls
```

Omit `--skip-controls` to run the four forward-only control replays as well.
The output directory contains new per-case traces, metrics, matched.csv and
summary.json. A new run measures preparation on the local host and rounds it
up to the next execution tick, so dispatch and finish times can change.
Run the following to check the four-aircraft subsets at the 12 archived triggers:

```sh
python -m experiments.six_aircraft.controls.check_matched_subsets experiments/six_aircraft/frozen.json experiments/six_aircraft/matched subset_checks.json
```
