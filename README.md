# Geometric Deadlock Certificates and Verified Trajectory Recovery

This repository accompanies *Geometric Deadlock Certificates and Verified
Trajectory Recovery for Quadrotor Swarms*. It provides formal proofs and
Python implementations of the certificate checks, continuous clearance
verification, offset-passage search, and nonlinear tracking.

| Location | Contents |
| --- | --- |
| Repository root | Lean proof project and an exact-arithmetic six-aircraft construction |
| [`certificates/`](certificates/) | Straight-passage certificates, minimum hitting set, and Bernstein motion bounds |
| [`offset_recovery/`](offset_recovery/) | Route-order certificates, staged refuge and parking search, and bounded-jerk recovery |
| [`tracking/`](tracking/) | Six-degree-of-freedom tracker and reference replay interface |
| [`examples/`](examples/) | Continuous-motion checks and a vector packing diagram |

## Run the Python examples

Use Python 3.12 and install the pinned dependencies in a virtual
environment. From the repository root, run the following commands.

```sh
python -m pip install -r requirements.txt
python verify_six_vs_four.py
python -m certificates.demo
python -m examples.check_motion
python -m offset_recovery.demo
python -m offset_recovery.motion_demo
python tracking/demo.py
```

To render the four-aircraft packing diagram, install the plotting
dependency and supply an output path.

```sh
python -m pip install -r examples/requirements.txt
python examples/render_packing_geometry.py packing_geometry.pdf
```

The runnable examples generate their own layouts and trajectories.
The tracking documentation describes the archived inputs needed to
replay a manuscript run. The offset recovery documentation describes
its trajectory generation and the backend interface.

## Lean proof project

The project pins Lean 4.36.0 and Mathlib v4.36.0 at commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The Lake manifest pins the transitive dependencies. The compiler and axiom-check output are in `verification.txt`.

## Reproduce the checks

Install [Elan](https://github.com/leanprover/elan) and run the following commands from the repository root.

```sh
lake exe cache get
lake build
```

To print the axiom dependencies directly, run the following file checks after the Mathlib cache is available.

```sh
lake env lean RouteExchangeCertificate.lean
lake env lean OnlinePacking.lean
lake env lean GeneralPacking.lean
lake env lean PortalTerminalCut.lean
lake env lean AxialExchangeCertificate.lean
```

The checks reported only `propext`, `Classical.choice`, and `Quot.sound` for all 11 declarations with `#print axioms` commands.

## What is formalized

| File | Main checked statement |
| --- | --- |
| `RouteExchangeCertificate.lean` | `RouteExchangeCertificate.forcedRetreat` proves the route-order exchange obstruction for two continuous progress traces. |
| `OnlinePacking.lean` | `OnlinePacking.fourAircraftBlocked` combines the lateral packing bound with a continuous first-boundary argument for the four-aircraft obstruction. |
| `GeneralPacking.lean` | `GeneralPacking.firstAdvanceBlocked` gives the first-advance obstruction for any two equal-size rows. `GeneralPacking.rankedBounds` proves the transverse interval at each rank. |
| `PortalTerminalCut.lean` | `PortalTerminalCut.noCrossing` proves the separator obstruction for a continuous trajectory. |
| `AxialExchangeCertificate.lean` | `AxialExchangeCertificate.forcedRetreat` proves the straight-axis two-aircraft special case. |

The Lean statements take the geometric and continuity hypotheses as explicit premises. The online implementation is responsible for establishing those premises for the map and aircraft under consideration. These files formalize the geometric certificate implications listed above. The trajectory optimizer, braking implementation, and experimental results are evaluated separately in the paper.

## Six-aircraft example

Run `python verify_six_vs_four.py` to check the six-aircraft certificate and explicit paths for individual subgroups. The program computes the exact minimum pair distance during each segment by minimizing a quadratic over the interval of a shared interpolation parameter. Each segment admits a rest-to-rest quintic time law, so the paths have continuous position, velocity, and acceleration. Arbitrary positive speed, acceleration, and jerk limits can be met by increasing the segment times.

The six-aircraft certificate requires at least one retreat. The checked six-aircraft recovery retreats exactly one aircraft by $1.15d$. All 15 four-aircraft subsets have paths with nondecreasing axial progress and pair separation at least $1.02d$ throughout.

## Browser check

`editor-links.json` provides three links for the [Lean Web Editor](https://live.lean-lang.org/), together with the SHA-256 hash of the source text after LF line-ending normalization. Each link embeds the matching source file in its URL fragment according to the [Lean4Web sharing format](https://github.com/leanprover-community/lean4web/blob/main/doc/Usage.md). The editor evaluates it with the service’s current stable Mathlib project. Use the pinned project above to reproduce the exact toolchain and dependency set.
