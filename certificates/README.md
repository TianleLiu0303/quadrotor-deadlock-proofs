# Online geometry and continuous motion checks

`straight_passage.py` implements the axial exchange and four-aircraft
packing searches used in the flight experiments. Run the synthetic
pair, four-aircraft, and wider-passage cases from the repository root.

```sh
python -m certificates.demo
```

Supply a safe planar snapshot. `positions` and `goals` have shape
`(aircraft, 2)`. `neighbors` gives the indices in the observer's snapshot.
The map supplies `lower` and `upper` workspace corners, `walls` with
shape `(obstacles, 2, 2)`, `radius` for wall clearance, and `separation`
for the minimum center distance. All distances are in meters.
`retreat_budget` defaults to zero and `goal_radius` bounds the terminal
position tolerance. Use these checks with a consistent task axis and
with a map that uses the same coordinates as the snapshot.

The pair search covers the full axial interval where order could
reverse. The packing search selects two neighbors in each direction
and checks a finite grid of trial advances. A returned witness requires
at least one of its members to retreat beyond the specified budget. An
empty result leaves feasibility undetermined. The general 2k-aircraft
statement and exact six-aircraft construction are in the Lean project
and `verify_six_vs_four.py` at the repository root.

`minimum_hitting_set` gives the smallest group meeting every supplied
witness. Its size gives a lower bound on how many aircraft must retreat
at the common reference state. Each returned set is a candidate for
motion planning and must still pass trajectory verification.

See [continuous motion checks](MOTION.md) for the constant-jerk verifier.
