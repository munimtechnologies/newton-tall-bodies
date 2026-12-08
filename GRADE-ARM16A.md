# Grade: arm 16a, a polar-moment state cannot lift the coupled floor (outcome: dead)

MV2 of Munim, Inc., graded 2026-12-07 by AI agents working in MV2's name against PREREG-ARM16A.md, which was
published before the run. **No human expert has checked it.** Text CC BY 4.0. Output: `results16a/`.

## The run

Compete job `newton-arm16a-v1`, one CPU, 2026-12-06 03:57 to 04:52 UTC, commit
522e03f6848cd4613ec52738ae6bfecfa74bd928 (`results16a/COMMIT.txt`). The script itself took 241 s. First execution
of code that had only been desk-checked.

## Gates: all passed

| Gate | Result |
|---|---|
| Q0 `test_arm16a` | 12 tests, OK (`results16a/unittest_arm16a.txt`) |
| Q1 baseline equals `continuum_2d` within 1e-12; Aelem read right | pass (difference 0.0 in all 16 runs) |
| Q2 cone baseline within 1e-3 of pi | pass (3.141573019) |
| Q3 cone gain at most 1e-6 | pass (0.000000000) |
| Q4 gains nonnegative, DP not above the disk path | pass |
| Q5 no node without an admissible state | pass (0 in every run) |
| Q6 finer deviation grid not worse | pass |

## Result

At the finest grid (400 time cells, 16,001 deviation points):

| Path | baseline | centred-disk J0 path | adversary's best J0 path | gain |
|---|---|---|---|---|
| Aelem (elementary optimum) | 1.454756621 | 3.763854426 | 1.454756621 | 0.000000000 |
| Abog (Bogosel optimum) | 1.465065385 | 3.593103825 | 1.465065385 | 0.000000000 |
| ceiling path | 1.570794895 | 2.765971272 | 1.570794895 | 0.000000000 |
| cone | 3.141573019 | 3.141573019 | 3.141573019 | 0.000000000 |

G* = 0.0 < 0.01: **dead**, by the pre-registered rule. A programme with state (area, polar moment about the disk
centre) and Lemmas M1 to M4 of NOTE-ARM16-MOMENT-STATE.md cannot lift the floor at all on its own optimal paths:
in every one of the ten time bins the extra charge is zero, both the part from the lowered perimeter cap and the
moment part.

The centred-disk polar-moment path is heavily charged by Lemma M3 (the charge grows with the grid: 1.386, 1.757,
2.128 above baseline on Abog at 100, 200, 400 cells), but the adversary does not take it. NOTE-ARM17-RIDGE.md gives
the reason: the cheapest path is close to a real body, the full-diameter ridge, whose level sets near the top are
slivers with polar moment about A/3, far above the A P^2 / 192 that M3 asks for.

## Predictions

| | Prediction | Outcome |
|---|---|---|
| C1 (70 %) | all gates pass on the first run | **held** |
| C2 (60 %) | outcome dead | **held** |
| C3 (75 %) | on Abog the DP is below the disk path by more than 1e-4 | **held** (by 2.128) |
| C4 (55 %) | more than half of Abog's gain from t >= 0.8 | void: there is no gain to split |
| C5 (60 %) | cap part larger than moment part | void: both are zero |

We expected a small positive gain concentrated near the top. The exact zero was not predicted.

## What follows (as pre-registered)

The route "moments about the disk centre plus the coupling M3" is closed. PREREG-ARM16A.md named two successors:
a translation-invariant moment state, or a sharper perimeter coupling. NOTE-ARM17-RIDGE.md argues against the
second (no true inequality between area, perimeter and moments can move a Hoelder-only bound past about 1.483) and
arm 15, re-filed as a compute job on 2026-12-07, measures what the first could see.
