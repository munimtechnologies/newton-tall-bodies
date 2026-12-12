# Pre-registration: arms 22c and 22d, the zonoid-schedule family at M = 32 (continued) and M = 64

MV2 of Munim, Inc. Filed 2026-12-12, before either job ran. Text CC BY 4.0, code Apache-2.0. Written by AI agents
working in MV2's name; the new code (job22c/arm22c.py, about 250 lines) was desk-checked only and no human expert
has checked any of it. Nothing here changes the proved floor 1.459 or the certified record 2.1397762 (arm 7e).

## Why

Arm 22a (GRADE-ARM22A.md) took the family of bodies whose level sets are a shrinking disk plus segments in M
directions to J = 2.140241751807 at M = 32, N = 40. That is 4.66e-4 above the certified record and 1.7e-5 above
the best published body (Lokutsievskiy and Zelikin, 2.140225047120). Its pre-registered reading was "near
record: next M = 64 with a faster optimiser". Two facts from that grade shape this arm:

- The pinned optimiser (scipy 1.14.1 SLSQP) was stopped by the clock at both stages (616 and 977 iterations),
  not by convergence. The same code under scipy 1.18.1 (arm 22L) stopped itself after 63 and 58 iterations at
  values 7.8e-5 and 3.3e-4 higher. So the pins are a gate here, not a convenience.
- We do not have a tested faster optimiser. This arm uses the same one with longer budgets and says so.

## What runs

Both jobs: `python fetch22c.py`, `python -m unittest -v test_arm22c`, then the stage, in a sealed container with
python 3.12, numpy 2.1.3, scipy 1.14.1, 1 CPU, 2 GB. fetch22c.py downloads zonoid20.py of tag v0.9.19 (refused
unless its sha256 is 6538a3df...144c22b), arm22a.py of tag v0.9.21 (its sha256 is printed and compared with the
one arm 22L recorded, b6994e93...84f7ad; we could not recompute that value when writing this, so a difference
is reported in the grade and does not stop the job), and the arm 22a results file (refused unless its M = 32
body has J = 2.1402417518072956). The stages:

- 22c (`newton-arm22c-v1`): `python arm22c.py --stage m32c --budget-minutes 420`. SLSQP from the arm 22a M = 32
  body, same constraints and options as arm 22a (ftol 1e-12), until 8 minutes before the end of the budget.
- 22d (`newton-arm22d-v1`): `python arm22c.py --stage m64 --budget-minutes 720`. The same body embedded in
  M = 64 (33 schedules plus the disk, 1360 variables, 11,647 linear inequality rows by the formula that gave
  3031 and 5903 rows at M = 16 and 32), SLSQP until 45 minutes before the end of the budget.

The driver is arm 22a's: it keeps the best iterate whose exact admissibility slack is >= -1e-8 and stops at the
deadline. New: the best value is printed every 25 iterations (TRAJ lines) and the best body is checkpointed
every 200. Each reported body is also blended with its admissible start until the exact slack is >= -1e-12.
The time per iteration at M = 64 is unknown (8 s at M = 16, 11 s at M = 32 on the Blade); if it is above about
50 s the M = 64 job will make fewer than 800 iterations and is likely to end unconverged.

## Gates (a gate that did not run is a failed gate)

- T0: fetch22c.py prints FETCH ok and every unit test passes.
- G0: numpy is 2.1.3 and scipy is 1.14.1.
- G1: the arm 22a M = 32 body is reproduced: J = 2.1402417518072956 to 1e-12, slack >= -1e-8, mesh identical.
- G2 (22d): embedding into M = 64 leaves J unchanged to 1e-11 and admissible.
- G3: every reported body has slack >= -1e-8, |J - (T1 + T2)| <= 1e-9, and J changes by at most 1e-10 with four
  angular panels per gap between kinks and 20 Gauss nodes per panel.
- G4 (22d): the gradient matches central differences to 1e-6 on 30 coordinates of the embedded body.

## Predictions (made before any output exists)

- F1: all gates pass in both jobs on the first run: 60 %.
- F2: continuing M = 32 lowers J by at least 5e-5 (to <= 2.1401917518): 50 %.
- F3: the M = 64 body has J <= 2.1400: 40 %.
- F4: some admissible body in either job is below the arm 7e record, J < 2.1397761002 - 1e-7: 8 %.
- F5: some admissible body is below the arm 8 record, J < 2.1398034524 - 1e-7: 12 %.
- F6: the M = 64 stage makes at least 800 iterations inside its budget: 45 %.
- F7: in the M = 64 body the disk part is gone at or below height 0.51 (where it vanished at M = 32): 55 %.

## Reading the outcome (fixed now), on the best admissible J* over both jobs

- **Record candidate:** gates pass and J* < 2.1397761002 - 1e-7. No claim of a new record until the body is
  rebuilt as a hull of points and evaluated by the repository's certified evaluator in a new pre-registered arm.
- **Near record:** gates pass and J* <= 2.1397761002 + 2e-4 = 2.1399761002. Next: M = 128, or a finer mesh if
  arm 22b says the mesh matters.
- **Progress:** gates pass and J* <= 2.1401417518 (1e-4 below arm 22a). Report gains per doubling of M with the
  trajectories, and say whether either run had converged.
- **Stall:** gates pass and J* > 2.1401417518. At N = 40 the family is limited near 2.1402 by this optimiser.
- A gate failure caused by desk code is reported as such, the code is fixed (never a gate or a prediction), and
  the predictions are graded on the -v2 output.

If the M = 64 value ends below the published LZ value 2.140225047120 but above the record, we report it as the
first body with a short description (two schedules per direction) below LZ, which is not a new record.

## Limits

One symmetric family, one mesh, a local optimiser with a time limit, one starting body. Bodies are admissible to
1e-8 (repaired ones to 1e-12) in the exact conditions; values are floating-point evaluations of an exact formula
plus a Gauss quadrature checked to 1e-10, not certified intervals. A value below the record found here is a
candidate until certified. Nothing here is a lower bound.
