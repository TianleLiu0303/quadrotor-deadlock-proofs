# Offset-passage recovery

`geometry.py` implements planar occupancy-grid routes and a conservative
route-order exchange certificate. `staged.py` implements the search that
first tries the original head-only recovery, then additional reachable
refuges, and then one parking move for an aircraft outside the witness.
Parking and refuge candidates are screened against free lattice regions
and through routes. `motion.py` runs the route, dynamics, and continuous
clearance checks before dispatch. `dynamics.py` contains the exact
constant-jerk recursion and Bézier bounds. `refinement.py` fits smooth
trajectories over the selected reservations using Clarabel.

## Run the geometry example

With NumPy and SciPy installed, run from the directory containing the
`offset_recovery/` package.

```sh
python -m offset_recovery.demo
```

The example generates a straight corridor with rooms from code. It checks
a zero-retreat certificate for a two-aircraft exchange and computes
reachable parking candidates for a third aircraft.

## Execute a recovery

Install Clarabel alongside NumPy and SciPy, then run this separate
four-aircraft example. The JSON summary includes the certificate trigger,
selected recovery, final arrivals, and continuous clearance bounds.

```sh
python -m offset_recovery.motion_demo
```

`offset_recovery.motion.simulate(world, starts, goals)` accepts a `Map`
and two arrays of planar start and goal positions. It returns metrics,
time-indexed states, and jerk commands. It executes the reserved brake
on a detected conflict and holds at rest if no candidate passes verification.
The nominal planner uses minimum-jerk seeds. The post-stop planner uses
the same quantized S-curves, reservations, and convex motion refinement
as the offset study.

## Integrate another motion backend

`staged_recover(backend, original, diagnostics, world, measured,
stopped, goals, pair, field, nominal, backup_inputs, capped)` can also
use a compatible backend. `staged.install(run_bend, diagnostics)` adds
the staged search as a wrapper to a locally available `run_bend` module
with that interface.

The backend provides `Aircraft`, `exchange`, `plan_motion`, `Leg`,
`yielding_options`, `candidate_legs`, `schedule`, `rollout`, `bounds`,
`smooth_schedule`, `sampled_retreat`, `outward_bound`, `arc_lengths`, and
`DT`. States have layout `(aircraft, derivative, coordinate)` with the
position at derivative index zero. Time-indexed states carry an initial
time dimension. Positions, goals, map distances, and route lengths are in
meters. `diagnostics` is a per-run dictionary that records the branch status.
The default research budget is 8.5 seconds. A branch is only accepted
after the integrated backup and candidate are verified by the backend.

The archived five-layout experiments used frozen maps and tasks, measured
compute holds, and an independent replay audit. The public examples generate
their own inputs.
