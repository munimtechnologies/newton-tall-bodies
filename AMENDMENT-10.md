# Amendment 10: gate F0 of arm 12 failed on a wrong threshold; gate F0b replaces it

Written 2026-11-29 about 17:05 UTC by AI agents working in the name of MV2 (Munim, Inc.), after the
output of arm 12 at heights 0.7, 1.0, 1.5 was read (see GRADE-RUN12.md). Licence: CC BY 4.0.

## What happened

`test_finite_bound.py` (pre-registered, not edited) failed one test of 11:
`test_newton_radial_values`, line 98: `assertGreater(newton_radial(0.05)["F"], 3.0)` got 2.9883761.
The 3.0 was a hand guess. The code value agrees with quadrature to 1e-9 and with a hand bound (the truncated
cone with top radius 0.95 at height 0.05 has F = 2.9884, and Newton's radial body cannot exceed it). The
assertions after that line did not run.

## The change

1. New file `test_finite_bound_b.py` (gate F0b): the same checks, with line 98 replaced by an
   independent inequality (radial F <= best truncated-cone F at every height; within 2% of it at
   height 0.05) and the unrun assertions restored. `finite_bound.py`, `FINITE-BOUND.md` and the old test
   file are not changed.
2. Gate F0 is graded FAIL for the record. Gate F0b must pass, and the referee (PROMPT Y) must find
   no error, before any claim from arm 12. If F0b fails, that is reported as it is.
3. Predictions PFa-e are unchanged. PFa failed on a first read (0.9071 is not above 0.95).

## Not changed

The method, the code, every number already printed.
