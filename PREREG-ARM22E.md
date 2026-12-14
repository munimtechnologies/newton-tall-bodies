# Pre-registration: arm 22e, the zonoid-schedule family at M = 64 with a working-set optimiser

MV2 of Munim, Inc. Filed 2026-12-14 (about 19:00 UTC), before the job ran and before any of its output existed.
Text CC BY 4.0, code Apache-2.0. Code: `job22e/arm22e.py`, `job22e/fetch22e.py`, tests `job22e/test_arm22e.py`.
Desk-checked only (no shell in the run that wrote them). Work by AI agents working in MV2's name; no human expert
has checked it. Nothing here changes the proved floor 1.459 or the certified record 2.13976606 (arm 7f).

## Question

Bodies whose level sets are a shrinking disk plus segments in M equally spaced directions (two-fold symmetric)
reach J = 2.140226909025 at M = 32 (arm 22c, converged, GRADE-ARM22C.md), 1.86e-6 above the best published body
(Lokutsievskiy-Zelikin, LZ, 2.140225047120). Does M = 64 go below LZ, and how far? A body of this family has a
short description (a disk radius and 33 segment lengths as functions of height), unlike the certified record, a
hull of 198 points. A member below LZ would be the first body with such a description below the best published
one. It would not be a new record.

## Why a new optimiser

Arm 22d ran M = 64 with all 11,647 linear inequality rows. SLSQP took 74 to 745 s per iteration and the container
was lost after 703 minutes with no body saved (GRADE-ARM22D.md). SLSQP's quadratic subproblem is solved through a
non-negative least-squares problem whose cost grows with the number of rows, so we pass it only the rows that
can matter.

## What runs (sealed job `newton-arm22e-v1`, python:3.12, numpy 2.1.3, scipy 1.14.1, 2 CPUs, 2 GB, 720 min)

`python fetch22e.py`, `python -m unittest -v test_arm22e`, then
`python arm22e.py --results arm22_m32c_results.json --out /out/results-arm22e --ckpt-dir /data/arm22e
--budget-minutes 660 --reserve-minutes 50`.

- fetch22e.py: zonoid20.py of v0.9.19 and arm22a.py of v0.9.21, both refused unless their sha256 equals the
  values printed by arms 22c and 22d; the arm 22c results file from main, refused unless its body has
  J = 2.140226909024852, M = 32, N = 40.
- Start: the arm 22c body embedded in M = 64 (33 schedules plus the disk, 1,360 variables, N = 40), or, if the
  checkpoint file in /data/arm22e exists and passes its checks (gate G5) and is lower, that checkpoint.
- Working-set SLSQP (ftol 1e-12) in rounds of at most 300 iterations. The working set is every row whose slack is
  below TAU = 5e-3 at the start, and grows by every row whose slack is below TAU at a round's end point or at the
  best body. Each round starts from the best exactly admissible body. Stop: converged (SLSQP status 0 in a round
  that added no row), stalled (two rounds in a row with no gain and no new row), or the deadline (660 - 50 = 610
  minutes after the program starts).
- A body counts only if zonoid20's exact admissibility check (exact minimum over angles) gives slack >= -1e-8.
  The working set changes speed, not soundness.
- The best body is written to /data/arm22e/checkpoint_M64.json every 10 iterations when it has improved and after
  every round, and to the output folder as body_M64.json at the end.

## Gates (a gate that did not run counts as failed)

- T0: FETCH ok, and every unit test passes.
- G0: numpy 2.1.3 and scipy 1.14.1.
- G1: the arm 22c body is reproduced: J = 2.140226909024852 to 1e-12, slack >= -1e-8, mesh identical.
- G2: the embedding into M = 64 leaves J unchanged to 1e-11 and admissible.
- G4: the M = 64 gradient matches central differences to 1e-6 on 30 coordinates.
- G5 (only if a checkpoint exists): it has M = 64, the same mesh, reproduces its J to 1e-12 and is admissible. If
  it fails, the job starts from the embedded body and G5 counts as failed.
- G3: the reported body has slack >= -1e-8, |J - (T1 + T2)| <= 1e-9, and J changes by at most 1e-10 under a
  quadrature with four panels per gap between kinks and 20 Gauss nodes per panel.

## Predictions (graded from arm22e_results.json of -v1)

- H1: all gates pass: 70 %.
- H2: the first round's working set has at most half of the 11,647 rows: 45 %.
- H3: mean optimiser seconds per iteration at most 30: 50 %.
- H4: the best body is below LZ (J < 2.140225047120 - 1e-7): 80 %.
- H5: the best body has J <= 2.1400: 40 %.
- H6: the stop rule "converged" fires inside -v1: 20 %.
- H7: the best body is below the certified record 2.13976606 - 1e-7: 3 %.
- Exploratory, written now so it cannot be fitted later: the gains per doubling of M were 1.36e-3, 1.07e-3 and
  5.2e-4 (M 4 to 8, 8 to 16, 16 to 32). A geometric continuation with ratio 0.49 puts a converged M = 64 body near
  2.13997 and the M -> infinity limit of the family near 2.13973, just below the certified record. We record the
  range [2.13993, 2.14002] for a converged M = 64 body.

## Reading the outcome (fixed now), on the best saved admissible body J*

- **Record candidate:** gates pass and J* < 2.13976606 - 1e-7. Not claimed until the body is rebuilt as a hull of
  points and certified by the repository's certified evaluator in a new pre-registered arm.
- **Below LZ:** gates pass and J* < LZ - 1e-7. Reported as the first body with a short description below the
  best published body, with its values as floating-point evaluations (not certified), and not as a record.
- **Progress:** gates pass and J* <= 2.140216909 (1e-5 below arm 22c).
- **Stall:** otherwise.
- If -v1 ends unconverged, `newton-arm22e-v2` (same code, same data key) resumes from the checkpoint and is
  graded the same way; the predictions above are graded on -v1 only.
- A gate failure caused by desk code is reported as such and fixed in a -v2 without changing a gate or a
  prediction.

## Limits

One family, one mesh (N = 40), one start, a local optimiser. Bodies are admissible to 1e-8 in the exact
conditions. Values are floating-point evaluations of an exact formula checked by a finer quadrature, not certified
intervals. Nothing here is a lower bound.
