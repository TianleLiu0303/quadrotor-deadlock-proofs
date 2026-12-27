# Reference run of the public experiment pipeline

We ran `bash reproduce.sh --output validation` on Linux x86-64 with Python
3.12.3, g++ 13.3.0, NumPy 2.4.3, SciPy 1.18.0 and Clarabel 0.11.1.
The eight steps took about 253 s with dependencies present. The checks use
only repository inputs. See the [machine-readable results](validation.json)
for timings, input hashes and numerical differences.

| Check | Result in this run |
| --- | --- |
| Fig. 2 | Removing any one aircraft permits passage with 1.02d minimum separation. The six-aircraft obstruction holds at the 0.10d retreat cap. |
| Fig. 3 | Reintegrating the three logged controls gives 8.850, 16.650 and 24.450 s. |
| Fig. 4 | The three policies finish 12/12 each. Four-aircraft tests certify 0/12 and six-aircraft tests certify 12/12. The paired median saving is 0.4875 s. |
| Identifiability | 8 of 16 obstructions certified. All eight misses have same-reading passages. No alerts on the 16 passable formations. |
| Four-aircraft tracking | Two reference flights at two integration steps. Peak sampled error is 1.138347 mm. |
| Table III | All 384 solves finish safely on both integration grids. All 384 pairs of control arrays match their archived digests. |

Of 48 starting formations, 12 have certified physical obstructions and 15
give a positive lower bound at tightened reference clearances. The slowest
measured preparation and solve was 0.960 s, charged as 13 ticks (0.975 s).
The minimum pair and wall bounds on the simulated flights were 0.27418 m
and 0.10380 m. The maximum tracking residual after accounting for the fixed
position bias was 1.043 mm.

On the 12 obstructed starts, Prune saved **0.291 s** against Scan with
newly measured waits. Matching only the recorded dispatch delays reproduced
the published **0.304 s**. On all 48 starts the corresponding savings were
0.063 s and 0.066 s. The comparison found zero difference in every stored
flight metric under matched delays. The table below comes from the same
run. CPU load can change these measurements.

## Table III check

384/384 safe flights on both meshes. 384 exact control pairs, 143 identical dispatch ticks.

| Method | Clock | First | D (mm) | Gap (mm) | Exchange (s) | Finish (s) | Obstructed (s) | Length (m) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Plain | Local | 27 | 8.63 | 3.40 | 3.104 | 7.467 | 7.945 | 22.459 |
| Plain | Matched delay | 27 | 8.67 | 3.40 | 3.161 | 7.525 | 8.008 | 22.460 |
| Plain | Paper | 27 | 8.67 | 3.40 | 3.161 | 7.525 | 8.008 | 22.460 |
| Scan | Local | 27 | 8.55 | 3.40 | 3.043 | 7.406 | 7.771 | 22.458 |
| Scan | Matched delay | 27 | 8.60 | 3.40 | 3.098 | 7.461 | 7.842 | 22.459 |
| Scan | Paper | 27 | 8.60 | 3.40 | 3.098 | 7.461 | 7.842 | 22.459 |
| Prune | Local | 39 | 8.48 | 3.40 | 2.980 | 7.343 | 7.480 | 22.457 |
| Prune | Matched delay | 39 | 8.53 | 3.40 | 3.032 | 7.395 | 7.538 | 22.458 |
| Prune | Paper | 39 | 8.53 | 3.40 | 3.032 | 7.395 | 7.538 | 22.458 |
| Guide | Local | 39 | 8.37 | 3.29 | 2.976 | 7.339 | 7.474 | 22.460 |
| Guide | Matched delay | 39 | 8.42 | 3.29 | 3.031 | 7.395 | 7.538 | 22.461 |
| Guide | Paper | 39 | 8.42 | 3.29 | 3.031 | 7.395 | 7.538 | 22.461 |

First counts starts successful on the first trial in both orders. Means use successful flights. Matched delay uses the new controls with the recorded wait. See comparison.json for every run.

- Prune (fresh, all vs Plain) saves 0.124 s across 96 paired observations.
- Prune (fresh, all vs Scan) saves 0.063 s across 96 paired observations.
- Prune (fresh, obstructed vs Plain) saves 0.465 s across 24 paired observations.
- Prune (fresh, obstructed vs Scan) saves 0.291 s across 24 paired observations.
- Prune (matched, all vs Plain) saves 0.129 s across 96 paired observations.
- Prune (matched, all vs Scan) saves 0.066 s across 96 paired observations.
- Prune (matched, obstructed vs Plain) saves 0.470 s across 24 paired observations.
- Prune (matched, obstructed vs Scan) saves 0.304 s across 24 paired observations.
