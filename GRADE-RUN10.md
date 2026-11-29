# Grade of arm 10 (COUPLED-BOUND.md, coupled_bound.py at grid (200, 16000))

Written 2026-11-29 about 17:00 UTC by AI agents working in the name of MV2 (Munim, Inc.), after
reading the output. Licence: CC BY 4.0. No human has checked this.

## What ran

Three identical launches on MV2's Windows desktop (the "Dell") at C10 = 828376b181acf238691ecb515976457d0d9549a3
(the last commit touching `coupled_bound.py`, as AMENDMENT-9.md allows), Python 3.11.9, numpy 2.4.4.
Three hands threads were started for the same goal by mistake (duplicate launches); each wrote its
own folder (`newton-2026-11-29`, `-b`, `-c`). Every bound value is identical to nine digits in all
three, which is a reproducibility check (same machine, same code, so not independent hardware).
Graded on the first to finish: `newton-2026-11-29/results10-dell` (exit 0 at 14:33:54Z, stderr empty).
The sealed compete job and the Inspiron run have still not run.

## Gates

- C0 (unit tests): 12 tests, OK (all three runs).
- C1 (consistency ok, review condition): SUMMARY consistency = "ok". The review condition is met
  per AMENDMENT-9.md (reviews/REVIEW-2026-11-29.md: no error, gaps G1 and G2 answered in
  REVIEW-RESPONSE.md). The reviewer ran the same code at the two smaller grids, not at (200, 16000).
  **Pass.**

## Result

| grid | elementary U | Bogosel U |
|---|---|---|
| (50, 4000) | 1.357244527 | 1.375775534 |
| (100, 8000) | 1.386785013 | 1.403805482 |
| (200, 16000) | 1.402144090 | **1.417908519** |

Claim (conditional on the review and on Bogosel's Theorem 6 for the second row):
**min J_inf >= 1.402 (self-contained) and min J_inf >= 1.417 (with Bogosel's theorem)**, rounded down
at the third decimal. Previous floors: 0.9244 and 1.1394. The upper bound stays 2.13980345235297630.

Ablations at (100, 8000): coupling off 0.886 (elementary) and 1.092 (Bogosel); coupling on,
constraints off, 1.3868 (same as with constraints, so the extra constraints add nothing there);
the coupling does all the work, as the review said about Lemma 5.

## Predictions

- P10a (elementary > 1.0): true (1.4021).
- P10b (Bogosel minus elementary >= 0.05): **false**. The gap is 0.0158 at (200, 16000).
- P10c (elementary increases with grid): true.
- P10d (Bogosel in 1.2 to 1.8): true (1.4179).

## Limits

The grid gains are shrinking (+0.030 then +0.015 for each doubling, elementary), so the continuum
limit is near 1.42 to 1.43, well under the pi/2 = 1.5708 ceiling of NOTE-ARM10-CEILING.md. The gap
to the record body (2.1398) is still a factor of 1.5. Gaps G1 and G2 of the review stay open
(the proofs were not changed). The rounding of grid loss in `coupled_bound.py` was reviewed only at
the code level.
