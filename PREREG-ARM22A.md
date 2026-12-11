# Pre-registration: arm 22a/22b, do zonoid-schedule bodies go below the certified record?

MV2 of Munim, Inc. Filed 2026-12-11, before either job ran. Text CC BY 4.0, code Apache-2.0. Written by AI agents
working in MV2's name; the new code (job22a/arm22a.py, about 300 lines) was desk-checked only and no human
expert has checked any of it. Code: arm22a.py, test_arm22a.py, fetch22a.py (python 3.12, numpy 2.1.3, scipy
1.14.1). Geometry, exact drag, exact admissibility and constraints: zonoid20.py of release v0.9.19, downloaded by
fetch22a.py and refused unless its sha256 is 6538a3df...144c22b (the value arm 21a printed). Starting body: the
M = 16 body of arm 20a, from results20a/arm20a_results.json. Jobs: compete `newton-arm22a-v1` (--stage m32)
and `newton-arm22b-v1` (--stage n80), 1 CPU, 2 GB, 270-minute budget each. Nothing here changes the proved
floor 1.459 or the certified record 2.13980345235297630.

## Question

Arm 20a (GRADE-ARM20A.md) found J = 2.140864098 with M = 16 directions on N = 40 steps, 1.06e-3 above the
certified record, and the M = 16 stage stopped at its iteration cap. The gains per doubling of M were 2.02e-3,
1.36e-3, 0.95e-3. The record body is symmetric under both reflections, so its level sets are limits of members
of this family. Does the family, pushed further, reach or pass the record? A body of this family below the
record would be a new best body for Newton's infinite-height problem with a readable description (two
schedules per direction), which the hull-of-points records do not have.

## What runs

Both jobs: `python fetch22a.py`; `python -m unittest -v test_arm22a`; then
- 22a: `python arm22a.py --stage m32 --out /out/results-arm22a --budget-minutes 270`: (A) SLSQP from the arm 20a
  M = 16 body for up to 1000 iterations or 25 % of the budget; (B) that body embedded in M = 32 (17 schedules
  plus the disk), SLSQP until 6 minutes before the end of the budget.
- 22b: `python arm22a.py --stage n80 --out /out/results-arm22b --budget-minutes 270`: (C) the arm 20a M = 16
  body refined to N = 80 steps (same body), SLSQP until 6 minutes before the end.

The driver keeps the best iterate whose exact admissibility slack is >= -1e-8 at any iteration and stops at
the deadline. Each reported body is also blended with its admissible start until the exact slack is >= -1e-12
("repaired J"). Reported: J, T1, T2, top half-length, acceleration indices at 0/45/90 degrees, the height at
which the disk part vanishes, slack, first-order residual, full schedules.

## Gates (a gate that did not run is a failed gate)

- T0: fetch22a.py prints FETCH ok (sha256 match) and every unit test passes.
- G1: the arm 20a M = 16 body is reproduced: J = 2.140864098102403 to 1e-12, slack >= -1e-8, mesh identical.
- G2: embedding into M = 32 (22a) or refinement to N = 80 (22b) leaves J unchanged to 1e-11 and admissible.
- G3: every reported body has slack >= -1e-8, |J - (T1 + T2)| <= 1e-9, and J changes by at most 1e-10 with
  at least four angular panels between kinks and 20 Gauss nodes per panel.
- G4: the gradient matches central differences to 1e-6 on 30 coordinates of the starting body of stage B / C.

## Predictions (made before any output exists)

- E1: all gates pass in both jobs on the first run: 55 %.
- E2: continuing M = 16 at N = 40 lowers J by at least 1e-4 (to <= 2.1407641): 45 %.
- E3: the M = 32 body has J <= 2.1403: 45 %.
- E4: some admissible body in either job has J < 2.13980345 - 1e-7 (below the record): 15 %.
- E5: N = 80 lowers the M = 16 value by at least 1e-4: 25 % (at M = 8 it gained only 2.5e-5).
- E6: the M = 32 body is closer to the record's anatomy than the M = 16 body: shorter top (< 0.52273) and faster
  axis fronts (acceleration at 0 degrees > 7.68): 60 %.

## Reading the outcome (fixed now), on the best admissible J* over both jobs

- **Record candidate:** gates pass and J* < 2.13980345 - 1e-7. No claim of a new record until the body is
  rebuilt as a hull of points and evaluated by the repository's certified evaluator in a new pre-registered
  arm, and the zonoid value is reproduced on a second machine.
- **Near record:** gates pass and J* <= 2.13980345 + 5e-4. Next: M = 64 with a faster optimiser.
- **Progress:** gates pass and J* <= 2.1407641 (1e-4 below arm 20a). Report the new gains per doubling of M.
- **Stall:** gates pass and J* > 2.1407641. The family's descent has stalled at this size; report it.
- A gate failure caused by desk code is reported as such, the code is fixed (never a gate or a prediction), and
  the predictions are graded on the -v2 output.

## Limits

One symmetric family, one mesh grading, a local optimiser with a time limit, two starting points that are the
same body. Bodies are admissible to 1e-8 (repaired ones to 1e-12) in the exact conditions. A value below the
record found here is a candidate until certified. Nothing here is a lower bound.
