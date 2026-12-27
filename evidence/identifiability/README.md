# Physical identifiability under 5 mm bias

Run the following from the repository root with Python 3.12, NumPy and assertions enabled.

```sh
python -B evidence/identifiability/verify.py
```

The command prints one row per formation. `required` reports whether the actual restart needs retreat. `alarm` uses only the readings, goals, strip geometry and bias bound. The last three columns describe the passage used to rule out an alarm, its duration in seconds and its minimum pair distance in millimetres.

| Cases | Actual state | Alarms | Verified passage |
| --- | --- | ---: | --- |
| A01–A08 | Retreat required | 0 | Same reading, opposite bias, 20.1 s each |
| B01–B08 | Retreat required | 8 | All compatible starts require retreat |
| C01–C08, D01–D08 | Zero retreat feasible | 0 | Actual start |

Each missed deadlock shares its reading with a feasible formation. Any alarm on that reading would also flag the feasible formation. This bounds sound detection on these 16 deadlocks at **8/16**. The progress-box check attains this bound with **0/16** false alarms on the passable starts.

## Frozen inputs

- [snapshots.npz](snapshots.npz) preserves the original 32 starts. Arrays `z`, `p` and `goals` give readings, recorded actual positions and goals in metres. `names` indexes the cases. Only the two planar coordinates enter the fixed-altitude test. The extra `park` array is unused. Each formation restarts with zero velocity and acceleration.
- [passages.json](passages.json) contains only the 24 physical passage witnesses. For A it retains the alternative waypoints and phase counts from `witness_A_points.json`. For C and D it retains the physical entries of `paths.json`, with `waypoints_mm` and `ticks_per_quarter` renamed to `points_mm` and `phase_ticks`. Coordinates are rational strings in millimetres. Each tick lasts 75 ms.

The checker verifies both file hashes. It reconstructs the exact actual positions as the readings plus 5 mm along each aircraft's travel direction, with signs (+,+,+,−,−,−). The recorded coordinates differ by less than 10⁻¹⁰ mm. Both representations are checked. The alternative subtracts 5 mm along the same direction. Opposite constant biases recover the same readings and preserve the ordinates and goals.

## What the command recomputes

1. **Physical certificates.** The checker uses 270 mm pair clearance and 100 mm wall clearance in a 900 mm strip. It places the exit faces 38.5 mm ahead of the exact midpoint of the two leaders. It runs the progress-box check with 5 mm uncertainty on the readings and zero uncertainty on the actual coordinates. Integer micrometre bounds enlarge the box at its rear and round transverse separations down. On each closed subbox, the checker tests every transverse order consistent with the locks. Exhausting the 2,600-node budget or leaving a face uncovered gives no certificate. Every such actual case must also pass the trajectory check.
2. **Alternative passages.** For each missed deadlock, the checker builds the path from the alternative start, aligns the two groups at ±147 mm around their midpoint, and lets aircraft 2 and 6 cross first. It matches all reconstructed waypoints and phase counts against the archive, checks monotone progress and exact goal arrival, and verifies 17 segments in 20.1 s. The minimum pair distance rounds to 270.671390 mm.
3. **Actual passages.** For C and D the checker reads the stored waypoints, recomputes the phase counts and checks the entire path. It repeats this check after translating each aircraft's path by its input rounding difference. Progress must never fall below its initial value. The final positions must lie within 80 mm of the goals.

All passage checks use four equal phases of duration T per segment with jerk (+w, −w, −w, +w), where w is the displacement divided by 2T³. This gives rest at each waypoint and a common monotone interpolation parameter. The checker minimizes every pair's squared separation over that parameter, splits wall checks at corridor bends and bounds speed, acceleration and jerk by 1.50 m/s, 2.08 m/s² and 8.00 m/s³. It uses rational arithmetic for feasibility decisions.

This audit starts from the frozen snapshots. It does not rerun the upstream simulator, optimize the C and D paths, or benchmark detector time. The compatible passage demonstrates ambiguity and is unsafe to assume executable from the unknown actual state.
