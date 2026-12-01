# Six-degree-of-freedom quadrotor tracking

`run_tracking.py` implements the closed-loop trajectory replay used in the paper. It integrates rigid-body position, velocity, quaternion attitude, angular rates, and four rotor thrust states. The feedback and rotor commands update every 5 ms. With a 12 ms rotor lag, the plant includes sinusoidal wind acceleration and thrust gain variation. The geometric controller follows the formulation of Lee, Leok, and McClamroch. [Controller paper](https://doi.org/10.1109/CDC.2010.5717652)

## Standalone example

Run these commands from this directory with Python 3.12 or newer.

```sh
python -m pip install -r requirements.txt
python demo.py
```

The example generates two synthetic parallel, rest-to-rest bounded-jerk references and calls the same simulator at 5 ms and 2.5 ms integration steps. It prints the sampled tracking error, goal count, pair and wall distances, and the largest difference between mesh values at common sample times. The process checks that both aircraft reach their goals and meet the sampled safety and tracking tolerances.

## Replay with the paper's reference inputs

Substitute the paths to the archived reference trajectories and baseline-comparison CSV in the command below. The two case names are `original` and `upper_out`. Omit `--case` to run both.

```sh
python run_tracking.py reference_archive.tar.gz comparison.csv tracking_output --case original
```

Each reference case uses the following entries in the tar archive.

| Entry | Contents |
| --- | --- |
| `cases/<case>/execution.npz` | `states` with shape `(T+1, N, 3, 3)` in position, velocity, acceleration order, `jerk` with shape `(T, N, 3)`, scalar `dt`, and planar `starts` and `goals` with shape `(N, 2)` |
| `cases/<case>/map.npz` | Planar `lower` and `upper` workspace corners and `walls` with shape `(M, 2, 2)`, using a lower and upper corner per rectangle |
| `cases/<case>/protocol.json` | `limits` containing `altitude_m`, `radius_m`, `separation_m`, and `acceleration_mps2` |
| `cases/<case>/summary.json` | `flight_sha256` for the execution file |

The comparison CSV supplies the `proposed` row for each requested case with `case`, `method`, `accepted`, `dynamics_clearance_pass`, `trace_sha256`, `finish_s`, `minimum_wall_bound_m`, and `minimum_separation_bound_m`. The runner checks the trajectory hash against both inputs and writes `tracking_summary.json` and one `<case>_tracking.npz` per case. The published simulation code and synthetic example are sufficient for the standalone run. The paper replay additionally requires the archived scientific inputs above.

The summary distinguishes the continuous clearance bounds supplied for the references from the sampled tracking and clearance values of the nonlinear execution. Its between-sample allowances apply under the plant model conditional on exact node states. Mesh refinement measures numerical sensitivity.
