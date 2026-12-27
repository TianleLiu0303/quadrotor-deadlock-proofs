# Six-degree-of-freedom quadrotor tracking

`run_tracking.py` implements the closed-loop trajectory replay used in the paper. It integrates rigid-body position, velocity, quaternion attitude, angular rates, and four rotor thrust states. The feedback and rotor commands update every 5 ms. With a 12 ms rotor lag, the plant includes sinusoidal wind acceleration and thrust gain variation. The geometric controller follows the formulation of Lee, Leok, and McClamroch. [Controller paper](https://doi.org/10.1109/CDC.2010.5717652)

## Section V-D · Recompute the two offset flights

From the repository root with Python 3.12 and NumPy, run both four-aircraft flights.

```sh
python -m pip install -r tracking/requirements.txt
python -m tracking.rerun --output build/tracking
```

For a shorter check, use `python -m tracking.rerun --output build/tracking-quick --quick`.
This runs the full duration of `original` at 5 ms only.

| Case | Duration (s) | Peak error at 5 ms (mm) | Peak error at 2.5 ms (mm) | Goals reached |
| --- | ---: | ---: | ---: | ---: |
| original | 46.425 | 1.138258 | 1.138347 | 4/4 |
| upper_out | 46.500 | 1.138258 | 1.138347 | 4/4 |

The largest sampled 3-D position error across aircraft, times and meshes rounds to
**1.14 mm**. Both integrations keep the 200 Hz feedback period fixed.
The runner writes `summary.json` and one `<case>_tracking.npz` per flight.
The NPZ contains the finest mesh run, its times, plant states, reference positions
and map. In the summary, `trace["1"]` and `trace["2"]` use one and two RK4
steps per feedback update. Inspect `max_tracking_error_mm`, `comparison` and
`ok`. A failed comparison or safety check returns a nonzero exit status.

The [inputs](reference/) are two original constant-jerk plans with the recorded
planning holds and a shared synthetic corridor map. The runner verifies their
SHA-256 digests. It checks the 75 ms reference cubics using
[Bernstein bounds](../certificates/motion.py) on four equal subintervals per tick.
For the 5 mm tube the tightened wall and pair thresholds are 105 and 280 mm.
These independently recomputed bounds can differ from the original scorer's
conservative bounds. The planner and its timing are held fixed.

The simulator starts each integration from the reference initial conditions
and hover thrust. It reads [archived scalar results](reference/expected.json)
only after simulation. The comparison covers duration, peak and RMS tracking
error, pair and wall distances, terminal error and speed, goals, command
clipping and the maximum common-node position difference between meshes.
It allows an absolute difference of `1e-9` in SI units. Counts must match exactly.

The nonlinear flight values are sampled observations for one deterministic
disturbance per case. Inter-sample allowances assume exact node states.
The mesh comparison measures numerical sensitivity. Downwash is omitted.
The separate strip recovery experiment in Section V-D is outside this command.

## Standalone example

Run `python tracking/demo.py` from the repository root.

The example generates two synthetic parallel, rest-to-rest bounded-jerk references and calls the same simulator at 5 ms and 2.5 ms integration steps. It prints the sampled tracking error, goal count, pair and wall distances, and the largest difference between mesh values at common sample times. The process checks that both aircraft reach their goals and meet the sampled safety and tracking tolerances.

## Optional archive interface

For a separate archive and comparison CSV, use the original interface below. Omit `--case` to run both cases.

```sh
python tracking/run_tracking.py reference_archive.tar.gz comparison.csv tracking_output --case original
```

Each reference case uses the following entries in the tar archive.

| Entry | Contents |
| --- | --- |
| `cases/<case>/execution.npz` | `states` with shape `(T+1, N, 3, 3)` in position, velocity, acceleration order, `jerk` with shape `(T, N, 3)`, scalar `dt`, and planar `starts` and `goals` with shape `(N, 2)` |
| `cases/<case>/map.npz` | Planar `lower` and `upper` workspace corners and `walls` with shape `(M, 2, 2)`, using a lower and upper corner per rectangle |
| `cases/<case>/protocol.json` | `limits` containing `altitude_m`, `radius_m`, `separation_m`, and `acceleration_mps2` |
| `cases/<case>/summary.json` | `flight_sha256` for the execution file |

The comparison CSV supplies the `proposed` row for each requested case with `case`, `method`, `accepted`, `dynamics_clearance_pass`, `trace_sha256`, `finish_s`, `minimum_wall_bound_m`, and `minimum_separation_bound_m`. This interface reads the continuous reference bounds from the CSV, checks the trajectory hash against both inputs and writes `tracking_summary.json` and one `<case>_tracking.npz` per case.
