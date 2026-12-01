# Continuous motion bounds

`certificates.motion.certify_constant_jerk` is a NumPy extraction of the
independent replay checker used for the offset-passage experiment. It
validates the discrete state recursion against the commands and encloses
the continuous cubic position and quadratic velocity on each interval
with their Bernstein control points. Pair clearance uses a separating
direction for each relative cubic, and wall clearance uses the distance
from a control-point bounding box to the obstacles and workspace boundary.

Run the synthetic check from the repository root with NumPy installed.

```sh
python -m examples.check_motion
```

The function accepts `states[t, aircraft, derivative, coordinate]` with
derivatives ordered as position, velocity and acceleration, and
`jerk[t, aircraft, coordinate]` held for `dt` seconds. Coordinates are in
SI units. Set `workspace_lower` and `workspace_upper` to the workspace
corners and supply each closed obstacle as its lower and upper corners.
Three-dimensional states with planar obstacle bounds use vertical
extrusion of the planar map. The required wall and pair clearances and
the speed, acceleration and jerk limits are explicit keyword arguments.

`MotionBounds.certified` reports whether the computed bounds meet all five
thresholds. An inconclusive result does not itself establish a collision.
The enclosures apply in real arithmetic. The implementation evaluates
them in floating point and accepts a configurable absolute state-update
tolerance. For uncertainty in tracking or coordinates, use appropriate
clearance margins in the input thresholds.
