# CertDAR

*CertDAR: Certifying Necessary Retreat and Recovering Quadrotor Trajectories in Fixed-Altitude Corridors*

**Can every aircraft reach its goal without backing up?** CertDAR uses corridor geometry to rule out impossible retreat limits. It then searches for a recovery and checks the motion continuously between control updates.

[Run the experiments](#run-the-experiments) · [Check the main results](#check-the-main-results) · [Reproduce the figures](#reproduce-the-figures) · [Lean proofs](#lean-proof-project)

## Run the experiments

**In a browser**, fork this repository, enable Actions in your fork, then
open **Actions → Reproduce CertDAR → Run workflow**. Choose **full** to
recompute all panels or **quick** to test the installation. The run page
shows the Table III comparison and provides a downloadable results archive.
Hosted runner load affects dispatch times.

From the repository root on **Linux or WSL2**, run

```sh
bash reproduce.sh
```

Use Python 3.12 with `venv` and a C++17 compiler (`g++`). The launcher checks
the [three Python dependencies](experiments/paired/requirements.txt) and
installs missing versions in a project-local environment. The first install
needs access to PyPI. An environment with the pinned packages works offline.
Use `PYTHON=python3.12 bash reproduce.sh` to select the interpreter. Allow
several minutes on a multicore CPU. No ROS, GPU or commercial solver is
needed for the experiments below.

| Study | What the command runs | Where to look |
| --- | --- | --- |
| [Fig. 4](experiments/six_aircraft/) | Fly the approaches again, run the detector and braking logic, then plan and check recovery on 12 layouts × 3 policies. | `fig4/summary.json` and 36 traces |
| [Table III](experiments/paired/) | Start six planner processes per trial. Optimize new splines using measurements with 5 mm bias, check the commands and simulate the nonlinear plant on two time grids. Run 48 starts × 4 methods × 2 orders. | `paired/results.md` and `paired/comparison.json` |
| [Offset flights](tracking/) | Reintegrate the four-aircraft, six-degree-of-freedom closed loop on two grids using the two original reference plans. | `tracking/summary.json` and state histories |
| [Identifiability](evidence/identifiability/) and archived checks | Check 32 formations and their witnesses, the Fig. 2 construction, logged Fig. 3 controls and the published Table III records. | `logs/archive_*.log` |

Open **`build/<timestamp>/summary.json`** for the overall verdict. In
**`paired/results.md`**, compare the new flights under local timing with the
same new commands under the published dispatch delays. The latter comparison
isolates timing variation from changes in the optimized motion.

The [full validation run](experiments/paired/validation.md) took about four
minutes after installation. All 384 pairs of newly computed control arrays
matched the archive. On the 12 obstructed starts Prune saved 0.291 s over
Scan with measured waits and 0.304 s with matched waits.

```sh
bash reproduce.sh --quick                     # small live panels and all archive checks
bash reproduce.sh --only paired --output build/my-table
python -B reproduce.py --only archive fig4 tracking  # also works on Windows with requirements.txt
```

Each run needs a new or empty output directory. Quick mode tests the pipeline
and covers two of the 48 Table III starts. To inspect the individual planner
messages, trajectories and numerical checks, see the [experiment guide](experiments/paired/).
Fig. 3 uses archived commands from the three planners. The external ROS
baselines and [Lean build](#lean-proof-project) are separate from the live runs.

## Fig. 2 · Five can pass, six require a retreat

![Left, five aircraft exchange positions using the vacant row. Right, all six are blocked under the retreat cap, then R1 backs up to let them pass.](examples/five_vs_six.gif)

Removing **any one** of the six aircraft lets the other five pass without retreat. The left panel removes F₁. On the right, the dashed line marks the obstruction when each aircraft can back up by at most **0.10d**, where *d* is the required separation.

After the cap is lifted, R₁ backs up by 1.15*d*. This path minimizes the **number** of retreating aircraft. The 1.15*d* maneuver illustrates one feasible distance. The panels show construction phases, so playback times have no physical units.

## Fig. 3 · Three planners on the same encounter

![Six simulated aircraft traverse a 0.40 m passage. CertDAR, PriDRAM+ and DLSC-GC share a clock, starts and goals.](examples/fig3_single_lane.gif)

This is the **only layout among the 18 in Table I** that all three planners completed safely. Aircraft 6 flies east while aircraft 1–5 fly west. The diamond marks a temporary berth. All three rows replay the [logged controls](examples/fig3/) at 2.5× speed and hold each run at its recorded finish.

| Planner | Finish (s) | Total path length (m) |
| --- | ---: | ---: |
| CertDAR | 8.850 | 21.964 |
| PriDRAM+ | 16.650 | 26.277 |
| DLSC-GC (OSQP) | 24.450 | 57.399 |

## Check the main results

The two checks below use separate six-aircraft datasets. Run them from the repository root with Python 3.12 and NumPy. The inputs and witnesses are included.

```sh
python -B evidence/identifiability/verify.py
python -B evidence/pruning/verify.py
```

**[What can the detector infer from biased readings?](evidence/identifiability/)** Of 32 stopped formations, 16 require retreat. With 5 mm of position uncertainty the detector certifies eight and raises no false alarms on the 16 passable starts. For every missed deadlock the script constructs a different formation with the same readings and a 20.1 s passage without retreat. This proves the 8/16 ceiling for these observations.

**[What does pruning save?](evidence/pruning/)** Table III covers 48 starts, four methods and two run orders. Pruning raises first-trial successes from 27 to 39. On the 12 obstructed starts it saves an average of 0.304 s over Scan. Across all 48 starts the saving is 0.066 s. Plain, Scan and Prune commit identical reference controls for each start. The verification script recomputes the table from the archived records. The [live experiment](experiments/paired/) measures new solve times and flight outcomes.

## Reproduce the figures

Use Python 3.12 in a virtual environment. From the repository root, install the dependencies and rebuild both GIFs in a separate directory.

```sh
python -m pip install -r examples/requirements.txt
python -m examples.render_demos --output build
```

For numerical checks alone, install `requirements.txt`. Run Python with assertions enabled.

| Figure | Command | What to check |
| --- | --- | --- |
| [Fig. 2](verify_six_vs_four.py) | `python verify_six_vs_four.py` | Standard library only. Eq. (6) gives 0.908913514 in units of *d*² for the 0.10*d* cap. All six five-aircraft subsets pass with minimum separation 1.02*d*. The checker also tests all 15 four-aircraft subsets and the six-aircraft recovery. |
| [Fig. 3](examples/replay.py) | `python -m examples.replay` | Check trace hashes, re-integrate the logged jerk commands, bound separation and wall clearance, and recover the times and path lengths above. |
| [Fig. 4](experiments/six_aircraft/README.md) | `python -m experiments.six_aircraft.verify` | Recheck the detector at the recorded decision ticks and verify 36 executions. Checking groups of up to four certifies 0/12 layouts. Including six certifies 12/12. All three policies finish all 12 missions. The paired median saving is 6.5 ticks of 75 ms, or 0.4875 s. |

The [Fig. 2 checker](verify_six_vs_four.py) minimizes the squared distance of each pair exactly over each phase. The same quintic time law drives the GIF and the [vector plot](examples/packing_geometry.pdf). Velocity and acceleration vanish at phase boundaries. Increasing phase durations accommodates any positive speed, acceleration and jerk limits.

### Additional examples

| Component | Run from the repository root |
| --- | --- |
| [Vector packing diagram](examples/render_packing_geometry.py) | `python examples/render_packing_geometry.py packing_geometry.pdf` |
| [Passage certificates](certificates/) and [motion bounds](examples/check_motion.py) | `python -m certificates.demo` and `python -m examples.check_motion` |
| [Width and axial offset sweep](evidence/certificate_domain/README.md) | `python evidence/certificate_domain/scan.py` |
| [Offset corridor recovery](offset_recovery/) | `python -m offset_recovery.demo` and `python -m offset_recovery.motion_demo` |
| [Six-degree-of-freedom tracking](tracking/) | `python tracking/demo.py` |

## Lean proof project

The project pins Lean 4.36.0 and Mathlib v4.36.0 at commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. Install [Elan](https://github.com/leanprover/elan) and run the following commands from the repository root.

```sh
lake exe cache get
lake build
```

| Source | Checked statement |
| --- | --- |
| [RouteExchangeCertificate.lean](RouteExchangeCertificate.lean) | `forcedRetreat` proves the route-order obstruction for two continuous progress traces. |
| [OnlinePacking.lean](OnlinePacking.lean) | `fourAircraftBlocked` combines lateral packing with a continuous first-boundary argument. |
| [GeneralPacking.lean](GeneralPacking.lean) | `rankedBounds` bounds the transverse position of each rank. `firstAdvanceBlocked` covers opposing rows of equal size. |
| [PortalTerminalCut.lean](PortalTerminalCut.lean) | `noCrossing` proves the separator obstruction for a continuous trajectory. |
| [AxialExchangeCertificate.lean](AxialExchangeCertificate.lean) | `forcedRetreat` covers a pair on a straight axis. |
| [RobustPacking.lean](RobustPacking.lean) | Lemma 1. Rank bounds and the measured-position obstruction for compatible starts. |
| [HistoryPacking.lean](HistoryPacking.lean) | Lemma 2. Transported intervals, the fixed-bias limit and use of the resulting bound. |
| [Staggered.lean](Staggered.lean) | Theorem 3. A separation chain excludes a face. The first-exit argument assumes a covering family of such exclusions. |
| [Asymmetric.lean](Asymmetric.lean) | Progress boxes with unequal faces, compatible starts and a common reference. |
| [Inflation.lean](Inflation.lean) | Corollary 2. Clearance under independent, constant translations. |
| [InformationCeiling.lean](InformationCeiling.lean) | Remark 1. The largest sound alarm and the finite-sample ceiling. The [32-formation check](evidence/identifiability/) supplies the numerical witnesses. |
| [FixedBias.lean](FixedBias.lean) | Position-error tubes, fixed-bias clearance and optional calibration conditions. |
| [Recovery.lean](Recovery.lean) | Proposition 2 and Theorem 4. Residual witnesses after braking, consistent ordering and separation during staged recovery. |
| [TurnTime.lean](TurnTime.lean) | Equation (11). Scalar displacement and time bounds under the stated speed and jerk hypotheses. |

The project checks mathematical implications under explicit hypotheses.
The detector must still establish these hypotheses for each map and formation.
The implementation, numerical witnesses and flight simulations have separate checks.
The build does not establish that the online optimizer always finds a trajectory.

After building, run `lake env lean InformationCeiling.lean` to inspect the
information bound, or substitute another module name. The [build record](verification.txt)
lists source hashes and 82 axiom reports from the 14 modules imported by
[DeadlockCertificates.lean](DeadlockCertificates.lean). Six reports use no axioms.
The other 76 use only `propext`, `Classical.choice` and `Quot.sound`.
The [browser links](editor-links.json) cover a subset of the sources and use
the web editor's current Mathlib. Use the pinned Lake project for reproduction.
