# Fig. 3 execution records

The case `confirm_offset_delivery_04` uses a 3.60 m long, 0.40 m wide passage. [scene.json](scene.json) lists the map, starts, goals, reported outcomes and SHA-256 hashes. The three files are unchanged simulation logs from `paired_executions.tar.gz`. The DLSC-GC run uses OSQP in place of CPLEX.

| File | Original path in the archive | Finish tick |
| --- | --- | ---: |
| `proposed.npz` | `trace/proposed/confirm_offset_delivery_04/timed.npz` | 118 |
| `native.npz` | `trace/native/confirm_offset_delivery_04/flight.npz` | 222 |
| `dlsc_author_osqp.npz` | `trace/dlsc_author_osqp/confirm_offset_delivery_04/flight.npz` | 326 |

Run `python -m examples.replay` at the repository root. The [replay](../replay.py) uses the first reported finish tick and ignores any recording after that tick. It evaluates the constant-jerk cubic on each 75 ms interval. Each marker follows the recorded state up to mission completion and then stays at its last position.

Path lengths sum the six speed integrals using eight-point Gauss–Legendre quadrature per interval. The checker bounds the motion over 32 subintervals per tick using Bernstein control points. Its conservative lower bounds can differ from the archived clearance values because subdivision tightens the bounds. The required center separation and wall clearance remain 0.270 m and 0.100 m.
