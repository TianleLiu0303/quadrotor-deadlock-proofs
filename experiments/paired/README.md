# Table III · From biased measurements to tracked trajectories

[Full validation run](validation.md) · [Numerical comparison](validation.json)

Run `bash reproduce.sh --only paired` from the repository root. Use
`--quick` to inspect one matched pair (S01_A and S01_B, 16 trials).
The full run covers **48 starting formations**, four methods and two
orders per formation. The resulting 384 flights are repeated measurements
on the 48 starts. Only the order of execution changes on the second pass.

## What the planner sees

[inputs.json](inputs.json) contains the six initial positions, fixed biases,
release and heading settings, goals, order, map parameters and delay samples.
It contains no chosen trajectories or success labels. The six aircraft fly
at a nominal altitude of 0.5 m in the same 0.90 m offset passage.
Each aircraft observes its own horizontal position with a constant bias.
The simulator and the independent audit have access to the true positions.
The six planners exchange measurements, goals, proposed curves and votes.

The registry for the paper has SHA-256
`968eaa1d87cfc28a85c96dfda2498473c2a4e5c6acfdd4d5794e2ddaf8ec757c`.
The public file selects only the required inputs from that registry and the
154 delay samples per referenced trace. Its own SHA-256 is checked before
running. The delay samples are a timing proxy in microseconds. They specify
neither a radio model nor fresh measurements of the host network.

## What runs online

1. [run.py](run.py) constructs the common approach and brake from 16
   piecewise-constant jerk commands (1.2 s), then holds for 0.30 s.
   It integrates the nonlinear dynamics and takes a new biased reading
   at the stop. This experiment isolates post-braking recovery.
   [Fig. 4](../six_aircraft/) separately tests when to trigger recovery.
2. [experiment.py](solver/experiment.py) verifies a connector from the
   held reference. [actors.py](solver/actors.py) starts six Linux processes
   with 15 direct bidirectional pipes. Each process uses its own local
   optimizer and the same synchronous message protocol. The coordinator
   collects the agreed controls and checks the joint reference.
3. [reserve.py](solver/reserve.py) and [box_native.cpp](solver/box_native.cpp)
   compute lower bounds on maximum **reference** retreat from the six
   measurements. The physical thresholds are 270 mm between centers and
   100 mm to a wall. Accounting for 5 mm position bias and 2.5 mm tracking
   allowance yields 285 mm and 107.5 mm. The [independent checker](../../evidence/pruning/geometry.py)
   also tests the true stop at physical thresholds. The two tests answer
   different questions.
4. [caps.py](solver/caps.py) orders the trials. Plain tries zero, 6, 12, 24
   and 48 mm. Scan can move the zero trial behind the positive caps.
   Prune discards caps below the certified bound. Guide also proposes
   shifted positive caps. The code uses the internal name `bound` for Guide.
   The launcher retains the original rotation, drops the unreported pilot
   arm and reverses the order on the second pass.
5. [peer.py](solver/peer.py) solves local conic problems with Clarabel.
   Cubic B-splines start from fixed design templates in
   [forward.py](solver/forward.py), [tight.py](solver/tight.py) and
   [rprior.py](solver/rprior.py). These are warm starts shared across
   formations. The control points, neighbor constraints and acceptance
   votes are recomputed on each run. Execution requires six matching votes
   and a final [continuous reference check](solver/elbows.py).
6. Each 75 ms hold tick is charged to the flight. Preparation, the
   connector, process creation, communication, the online bound when used,
   optimization and verification contribute to the 8.5 s budget. Compiling
   the kernels and numerically integrating the plant are outside this
   budget. A late solution is discarded and the simulation holds.
7. [tracker.cpp](solver/tracker.cpp) simulates 6-DoF flight with 200 Hz
   feedback, fixed sensor bias, wind, thrust variation and 12 ms motor lag.
   Each planned 75 ms interval is tracked over 16 feedback updates (80 ms)
   with the corresponding derivative scaling. [score.py](solver/score.py)
   integrates from the original start twice, at 2.5 and 1.25 ms RK4 steps.
   Both runs must satisfy the safety, tracking, speed, acceleration and
   terminal tests. This is a numerical test of the closed loop.

## Read the results

The launcher places these files in the `paired/` subdirectory of the output.

| File | Inspection |
| --- | --- |
| `results.md` | New Table III rows, rows at the original dispatch delays, published rows and paired time savings |
| `summary.json` | Counts, exact-control matches, differences at matched delays, environment and any failures |
| `comparison.json` | All trials with caps, iterations, per-aircraft retreats and both timing conventions |
| `trials/S01_A/ingress.npz` | Nominal states and jerk, simulated stop and sensor reading |
| `trials/S01_A/0_Prune/` | Measured decision time, all planner messages, spline coefficients, jerk, tracked positions and scores for both grids |

The live experiment runs before [compare.py](compare.py) opens any published
outputs. The checker independently integrates the new jerk sequences, checks
the spline derivatives and continuous reference bounds, and compares the
control digests with [the archived records](../../evidence/pruning/).
For **matched delay**, it changes only the pre-dispatch hold to the published
tick count and flies the new commands again. Identical simulations can reuse
the freshly computed result. Neither timing convention replaces the new
controls with published controls.

**First** counts starts accepted on the first trial in both orders. **D** is
the peak physical axial retreat across the six aircraft on the fine mesh.
**Gap** subtracts the measured-state reference lower bound from the peak
reference retreat after the connector. **Exchange** starts at the request
and ends when the two groups have permanently exchanged axial order.
**Finish** includes approach and waiting and requires all aircraft to
maintain the terminal tolerances for 0.30 s. **Obstructed** averages finish
time over the 12 physically certified starts. **Length** sums all six
physical paths through arrival. Time and length use the 2.5 ms grid.

Timing changes with CPU load, and numerical libraries can change the chosen
iteration. The summary reports exact control equality and rounded table
equality separately. A safety failure, changed cap sequence or round count,
inconsistent certificate, or disagreement between the three unshifted plans
fails the audit. Timing variation alone does not. Compare all trial counts
before interpreting means, which use successful flights.

## Run without the archive during optimization

With the dependencies in [requirements.txt](requirements.txt) already installed,
the following commands separate the solver and the comparison. Use the same
environment for both and choose a new output directory.

```sh
python -B -m experiments.paired.run --output build/fresh
python -B -m experiments.paired.compare --output build/fresh
```

The first command needs the solver sources, frozen inputs and
`offset_recovery` dynamics. The second also needs `evidence/pruning`.
Native libraries are built from source inside the chosen output directory.
