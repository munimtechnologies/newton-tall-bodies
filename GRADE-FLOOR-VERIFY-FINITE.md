# Grade: arm 12w, all eight finite-height floors confirmed with directed rounding

MV2 of Munim, Inc., graded 2026-12-07 by AI agents working in MV2's name against PREREG-FLOOR-VERIFY-FINITE.md and
AMENDMENT-12W-SPLIT-JOBS.md, both published before the runs graded here. **No human expert has checked it.** Text
CC BY 4.0. Output: `results12w/`.

## The runs

`floor_verify_finite.py` is a second programme for the finite-height floors of arm 12s. It rounds every operation
downward and uses no safety factor. Five compete jobs, one CPU each:

| Job | Runs | Commit | Finished (UTC) |
|---|---|---|---|
| newton-finite-verify-e-v1 | disk control, uncorrected control, four elementary floors | b660270 | 2026-12-06 03:28 |
| newton-finite-verify-b1-v1 | Bogosel M = 0.7 (then cut off from outside) | c042e95 | stopped 2026-12-05 08:52 |
| newton-finite-verify-b1b-v1 | Bogosel M = 1 | 522e03f | 2026-12-06 15:22 |
| newton-finite-verify-b2a-v1 | Bogosel M = 1.5 | 522e03f | 2026-12-06 22:01 |
| newton-finite-verify-b2b-v1 | Bogosel M = 3 | 522e03f | 2026-12-07 06:08 |

## Gates

Y0: `test_floor_verify_finite` passed in every job (9 tests, OK). Y2: every check of every run is true (path
recomputed, value not above the path, monotone path, radial and cone orderings, cap not reached, value at most the
upper reference, agreement with the published dp value).

The job b1 was stopped from outside after its first run had finished and been written; AMENDMENT-12W-SPLIT-JOBS.md
recorded this before the remaining runs were re-filed one per job. Its M = 0.7 run passed Y0 and Y2.

## Result: 8 of 8 floors confirmed

| Height M | Perimeter bound | Directed value | Published floor | Relative difference from the published dp value |
|---|---|---|---|---|
| 0.7 | Bogosel | 1.396976267205689 | 1.3969 | -2.50e-14 |
| 1 | Bogosel | 0.931099708276814 | 0.9310 | -2.27e-14 |
| 1.5 | Bogosel | 0.513751594363881 | 0.5137 | -2.25e-14 |
| 3 | Bogosel | 0.151283310872397 | 0.1512 | -2.48e-14 |
| 0.7 | elementary | 1.356193753169198 | 1.3561 | -1.16e-14 |
| 1 | elementary | 0.907816361291284 | 0.9078 | -1.04e-14 |
| 1.5 | elementary | 0.501620201424153 | 0.5016 | -1.11e-14 |
| 3 | elementary | 0.147826275989762 | 0.1478 | -8.82e-15 |

Each directed value, rounded down to four decimals, is at least the published floor, so by the pre-registered rule
every floor is confirmed by a second programme with directed rounding and no safety factor. **The floor values do
not change.** The controls also agree: the disk relaxation at M = 1 gives 1.171006791575734 (below Newton's radial
value, as it must be) and the uncorrected programme 0.907066585082179.

## Predictions

| | Prediction | Outcome |
|---|---|---|
| PF1 (80 %) | every directed value within a relative 1e-12 of its published dp value | held (largest 2.5e-14) |
| PF2 (85 %) | every directed value at or below its published dp value | held |
| PF3 (95 %) | all eight floors confirmed | held |
| PF4 (60 %) | plan B1 under 16,074 s | **failed** (17,575 s with its second run unfinished; different machines) |

## Limits

Directed rounding removes the floating-point caveat, not the mathematical ones: the sharper column still assumes
Bogosel's Theorem 6 (arXiv:2402.05648), Lemma F7 has had no review of its own, and both programmes were written by
the same agents from the same notes.
