# Grade of arm 6 (AMENDMENT-5.md): exact-rim re-evaluation

Written 2026-11-28 at about 20:00 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. Outputs are in `results6/`; the copy of the test log has the machine path
replaced by `<B>`.

## Run

`inspiron/run6.sh` ran on the Inspiron machine at commit eab7a69 (`results6/RUN-INFO.txt`: clean
worktree), from 19:09:17 to 19:24:42 UTC on 2026-11-28, exit 0 (`results6/run6.log`,
`results6/DONE6.txt`). Who saw what, when: the machine's own hands report quoted the E0 / BODY /
CHAIN / SUMMARY lines at 19:27 UTC; this grade was written after reading them and the full
`results6/exact_results.json`.

## Verdicts under the pre-registered rules

| gate | rule (AMENDMENT-5.md) | outcome |
|---|---|---|
| E0 | every test of `test_exact_hull.py` passes, none skipped | **fail**: 8 ran, 6 passed, 2 errors |
| E1, arm 2 (lz-free-s0) | exact vs stored <= 1e-11; 60 vs 90 digits <= 1e-45, same structure; support <= 1e-12; admissible; <= LZ - 1e-6 | **pass**: exact - stored = 0.0; 60 vs 90 = 1.2e-58; support 6.7e-17 |
| E1, arm 1 (jinf-k2-s2) | same | **pass**: exact - stored = 0.0; 60 vs 90 = 2.1e-57; support 2.5e-91 |
| E2 (arm-3 chains n = 1, 4, 16, 64) | exact-rim change vs 50-digit closed form <= 1e-12 | **pass**: largest gap 6.2e-19 |
| E3 (exploratory) | none | lz-free-s1, jinf-k2-s0, jinf-k1-s0 all agree with stored values within 4.5e-16 |

Because E0 failed, the pre-registered labels do **not** apply: the record bodies are **not**
"re-evaluated exactly at the rim, to 60/90 digits" under Amendment 5, and arm 3 does **not** pass
C3''. The job's own summary says the same (`record_certified_arm2: false`,
`record_certified_arm1: false`, `C3_double_prime: fail`).

The exact-rim values of the two record bodies, at 90 digits (truncated here to 30):

* lz-free-s0: 2.139803452352976302338833548243 (150 points; 44 point facets, 254 rim triangles, 255 cones)
* jinf-k2-s2: 2.139937510758228916316366990541 (60 points)

## Why E0 failed (diagnosis, written after the values were seen)

Both errors are `ExactHullError: a point dominates the current apex everywhere`, raised in
`_next_entry` on the random test bodies (`test_tiling_precision_and_rotation`,
`test_against_verify_poly`). The cause is a sign error: s_j > s_i exactly where
dz - v.b > 0 (dz = z_j - z_i, v = z_j p_i - z_i p_j). So c = dz/|v| <= -1 means P_j **never**
overtakes P_i, and c >= 1 means P_j overtakes it everywhere. The code had the two branches
swapped. Random bodies contain low points hidden under a cone (c <= -1), and these raised the
error instead of being skipped. The record bodies and chains never contain such a pair with
the current apex, so their walks never reached that branch.

The bug could make the evaluator refuse a body, but it could not change a value it returned:

1. The c <= -1 branch only raised. A run that completed never reached it.
2. The c >= 1 branch returned "never overtakes" when the truth is "dominates everywhere". That
   can only happen if the current apex is not the envelope maximum. Every completed evaluation
   then checks every arc at its midpoint against the maximum over **all** points, and fails if
   any point is higher. All five bodies and four chains passed that check and tiled the disk
   (tiling error <= 4.9e-91).

This argument is ours, written after seeing the values, and has not been checked by a human.
The fix and a fresh run under it are pre-registered in `AMENDMENT-6.md` (arm 6b). Arm 6 itself
stays graded as above.

## What still stands

The record claims of arms 1 and 2 rest, as before, on their pre-registered tests P1 / P1L
(GRADE-RUN3.md): newton_hull and verify_poly agree within 2.7e-15 and 1.8e-13. Arm 6 adds a
third evaluator, sharing no code with the first two, that gives the same values to the last
double-precision bit, but under a failed test gate. Nothing was withdrawn: E1 passed for both bodies.
