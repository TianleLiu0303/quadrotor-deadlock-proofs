# Table III · Pruning infeasible retreat caps

The experiment covers 48 starts in 24 matched pairs. Each start has two runs
with reversed method order. From the repository root, use Python 3.12 and
NumPy with assertions enabled.

```sh
python -B evidence/pruning/verify.py
```

The checker reads only the two data files in this directory. It prints the
table and the paired comparisons, then exits with status zero on success.
It checks each printed table entry against the paper at the displayed precision.

| Method | First | D (mm) | ΔD (mm) | T_ex (s) | T (s) | T_12 (s) | L (m) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Plain | 27 | 8.67 | 3.40 | 3.161 | 7.525 | 8.008 | 22.460 |
| Scan | 27 | 8.60 | 3.40 | 3.098 | 7.461 | 7.842 | 22.459 |
| Prune | 39 | 8.53 | 3.40 | 3.032 | 7.395 | 7.538 | 22.458 |
| Guide | 39 | 8.42 | 3.29 | 3.031 | 7.395 | 7.538 | 22.461 |

## How the table is computed

Every method finishes 48/48 in each run. The checker averages the two
observations per start before taking a mean across starts. **First** counts
starts whose first attempted cap produced the committed plan. Both runs must
agree on the trials, round count and committed controls.

* **D** is the maximum of six recorded physical setbacks from the recovery
  request through settling. The maximum is taken separately in each run.
* **ΔD** is the peak axial setback of the reference spline after its eight-step
  connector, minus the common certified lower bound λ. The checker integrates
  the jerk commands and evaluates each cubic at its endpoints and at every
  interior zero of axial velocity. It uses the same λ for all four methods.
* **T_ex** runs from the recovery request to permanent exchange. **T** runs
  from launch to sustained arrival. Both include the measured preparation
  delay rounded up to 75 ms ticks. **T_12** restricts T to the 12 physical
  obstructions. **L** sums all six flown path lengths through arrival.

Prune takes four rounds on each of the 12 obstructions, compared with 16
for Plain and 12 for Scan. The paired mean savings are 0.470 s and 0.304 s.
Across all 48 starts Prune saves 0.066 s over Scan. The code computes these
differences from unrounded values. Plain, Scan and Prune commit identical
reference controls within every start. Different dispatch delays can still
change the flown trajectory.

## What the checker verifies

1. **Physical obstructions.** At each true stop, find the middle aircraft
   in each triple by transverse rank. For positive (270 mm − middle axial
   gap)/2, test all six possible first-exit faces 38.5 mm beyond the leaders'
   midpoint. The order constraints and packing inequalities exclude any
   smaller retreat on 12 starts in 12 different pairs. These are the T_12
   cases. The test alone makes no passability claim for the other 36.
2. **Reference lower bounds.** At the measured stops, use 285 mm pair
   separation and 107.5 mm wall clearance. The 15 positive recorded bounds
   are checked independently by enumerating transverse orders and subdividing
   the exit faces. The proof uses exact binary64 input ratios, outward-rounded
   boxes and integer square roots. One bound uses the open rear faces of the
   middle-pair argument. Fourteen use forward faces 24 mm beyond the midpoint
   for the leaders and at the midpoint for everyone else. A zero means the
   detector abstained. The checker verifies the reported bounds without
   repeating the online search for them.
3. **Upper witnesses.** For the 12 obstructions, exact integer segment
   distances check the independent reference paths against every pair and
   wall, including the initial translation from the measured stop. Their
   endpoints lie within 72.5 mm of the goals. A common monotone rest-to-rest
   time law on each chord preserves those distances. Increasing its duration
   satisfies the derivative limits. These paths bound the arbitrary-duration
   optimum from above. The largest bracket width is 2.423 mm. Averaging
   max(0, D_ref − upper) and D_ref − λ gives the Prune mean optimality-gap
   interval [2.45, 4.64] mm on this subset.
4. **Trial order and controls.** Plain tries 0, 6, 12, 24 and 48 mm. Scan
   moves zero to the end on an alert from the eight-step repacking probe.
   Prune skips caps strictly below λ. Guide inserts every positive grid cap
   shifted by λ, retains the original grid, then applies the same pruning.
   The checker reruns the probe and compares each attempted prefix with the
   schedule. It verifies control hashes, spline third differences, the link,
   terminal states, retreat caps and continuous reference clearance and
   derivative bounds using numerical Bernstein hull checks.

## Data and limits of reproduction

[`runs.csv`](runs.csv) has 384 rows in execution order for the four reported
methods. Each row contains the attempted caps in micrometres through the
successful trial, total rounds, dispatch ticks, SHA-256 digests of both
control arrays, and scalar simulation results. Exchange, arrival and length
come from the 2.5 ms integration. The six physical setbacks and fine arrival
come from the 1.25 ms replay. The distance minima and tracking, speed and
acceleration maxima span both meshes. The checker reapplies thresholds to
these records. The recorded times, distances, setbacks and trial outcomes
are inputs to this archive check. To optimize new plans, measure new timings
and integrate the nonlinear plant, run `bash reproduce.sh --only paired` at
the repository root. The [paired experiment](../../experiments/paired/)
checks the new controls against these records after the timed runs finish.

[`plans.npz`](plans.npz) stores numeric arrays only. The `inputs` axis order
is start (S01_A, S01_B, …, S24_B), position set (true stop, measured stop,
connector start, goal), aircraft, then x and y in metres. The first three
aircraft travel east. `lambda_um` holds the online lower bounds in the same
start order. Each `<case>_witness` stores the reference upper path after its
initial translation. The 56 distinct plans use keys `jerk_<digest>` and
`cp_<digest>`. Digests cover the C-order binary64 array bytes. Both data
files are checked before analysis, with line endings normalized for the CSV.

This is the follow-up experiment that preserved the original caps when
inserting shifted caps. Its frozen source registry SHA-256 is
`968eaa1d87cfc28a85c96dfda2498473c2a4e5c6acfdd4d5794e2ddaf8ec757c`.
The two method orders are repeated measurements on the same designed starts.
