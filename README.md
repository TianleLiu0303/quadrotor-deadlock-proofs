# CertDAR

*CertDAR: Certifying Necessary Retreat and Recovering Quadrotor Trajectories in Fixed-Altitude Corridors*

Can every aircraft reach its goal without backing up? CertDAR uses geometric
certificates to rule out retreat limits that no safe trajectory can meet.
The planner then searches for a recovery and checks the resulting motion.

[Lean proofs](GeneralPacking.lean) · [Verification log](verification.txt) · [Fig. 2 checker](verify_six_vs_four.py) · [Fig. 4 replay](experiments/six_aircraft/)

### Why the sixth aircraft matters

![Five aircraft pass without retreat. With all six present, one aircraft backs up to open a free row.](examples/five_vs_six.gif)

In Fig. 2, removing **any one** aircraft allows the remaining five to pass
without retreat. The left panel removes F₁. With all six present, at least
one must retreat by more than **0.10d**, where *d* is the required separation.
The right panel shows one feasible recovery with a retreat of 1.15d.
The panels compare construction phases. They do not measure flight time.

### Three planners on the same single-lane encounter

![Synchronized simulated flights for CertDAR, PriDRAM+ and DLSC-GC with OSQP on the same map.](examples/fig3_single_lane.gif)

Fig. 3 shows the only layout among the 18 in Table I that all three planners
completed safely. On this layout CertDAR finished in 8.850 s, PriDRAM+ in
16.650 s and DLSC-GC (OSQP) in 24.450 s. All rows share one simulation
clock at 2.5× playback speed. The diamond marks the temporary berth.

### Repository guide

| Location | Contents |
| --- | --- |
| Repository root | Lean proof project and an exact-arithmetic six-aircraft construction |
| [`certificates/`](certificates/) | Straight-passage certificates for pairs and opposing groups, minimum hitting set, and Bernstein motion bounds |
| [`experiments/six_aircraft/`](experiments/six_aircraft/) | Fig. 4 detector, common recovery solver, 12 fixed inputs and all 36 executed traces |
| [`evidence/certificate_domain/`](evidence/certificate_domain/) | Certificate outcomes as available width and within-row axial offset vary |
| [`offset_recovery/`](offset_recovery/) | Route-order certificates, staged refuge and parking search, and bounded-jerk recovery |
| [`tracking/`](tracking/) | Six-degree-of-freedom tracker and reference replay interface |
| [`examples/`](examples/) | Continuous-motion checks and a vector packing diagram |

## Reproduce Figs. 2 and 4

From the repository root, run the following commands with Python 3.12.

```sh
python verify_six_vs_four.py
python -m pip install -r requirements.txt
python -m experiments.six_aircraft.verify
```

For **Fig. 2**, the first command prints the retreat allowance $0.10d$, the
normalized squared bound $0.908913514$ from Eq. (6) and its rational enclosure.
Removing any one aircraft gives a verified five-aircraft passage with zero
retreat and minimum separation $1.02d$. The output lists all six removals,
all 15 four-aircraft checks, and the one-retreater six-aircraft recovery. [Figure 2](examples/packing_geometry.pdf)

For **Fig. 4**, the last command evaluates the online detector on each
observed decision tick, re-integrates the stored controls, checks continuous
safety and computes each layout's finish-time difference. With zero retreat
allowance, testing groups up to four certifies 0/12 layouts and testing
groups up to six certifies 12/12. All three policies finish all 12 missions.
The paired median finish saving is 6.5 ticks of 75 ms, or 0.4875 s
(0.488 s rounded). The twelve moving approaches have their own starts,
goals and release times. [Inputs, per-layout results and fresh closed-loop runs](experiments/six_aircraft/README.md)

Run the static width and axial-offset sweep with
`python evidence/certificate_domain/scan.py`. Each grid point records
the first accepted trial advance, where available. [Sweep protocol](evidence/certificate_domain/README.md) · [Width and offset figure](evidence/certificate_domain/certificate_domain.pdf)

## Other Python examples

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

To render the Fig. 2 packing diagram, install the plotting
dependency and supply an output path.

```sh
python -m pip install -r examples/requirements.txt
python examples/render_packing_geometry.py packing_geometry.pdf
```

The synthetic motion examples generate their own layouts and trajectories.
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

With all six aircraft present, the certificate requires at least one retreat beyond $0.10d$. A checked trajectory with one aircraft retreating $1.15d$ attains the lower bound on the number of retreaters.

## Browser check

`editor-links.json` provides three links for the [Lean Web Editor](https://live.lean-lang.org/), together with the SHA-256 hash of the source text after LF line-ending normalization. Each link embeds the matching source file in its URL fragment according to the [Lean4Web sharing format](https://github.com/leanprover-community/lean4web/blob/main/doc/Usage.md). The editor evaluates it with the service’s current stable Mathlib project. Use the pinned project above to reproduce the exact toolchain and dependency set.
