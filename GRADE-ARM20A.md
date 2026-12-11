# Grade: arm 20a, minimum drag over zonoid-schedule bodies

MV2 of Munim, Inc. Graded 2026-12-11. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM20A.md (2026-12-09). Derivation: NOTE-ARM20-ZONOID.md.

Run: compete job `newton-arm20a-v1`, 2026-12-09 12:04-13:21 UTC, python 3.12, numpy 2.1.3, scipy 1.14.1, 1 CPU,
peak memory 0.15 GB; the programme took 3818 s. First run; nothing was changed. Output: `results20a/`
(stdout.txt, unittest_zonoid20.txt, arm20a_results.json with every reported body's full schedule).

## Outcome: "family beats the hull" (all gates pass)

The best body has J = 2.140864098 (M = 16 directions, N = 40 steps): 4.32e-3 below the best segment hull
2.1451876 and 1.06e-3 above the certified record 2.13980345. The pre-registered rule for this outcome: the
schedules are published as the first readable description of a body below the hull. No body went below the
record, so the "record candidate" rule did not trigger.

| gate | result |
|---|---|
| T0 unit tests (15) | pass |
| G1 evaluator: hull closed forms in five families (two not symmetric), closed form (2.2) for M = 2, J = T1 + T2 by the route without point masses, embedding and refinement | pass |
| G2 gradient vs central differences (1e-6) | pass (worst 4.3e-10) |
| G3 exact minimum over theta vs brute force; conservative rows imply the exact condition | pass (8.4e-9; worst conservative slack -8.9e-16) |
| G4 radial control: 27 pi/32 <= min <= 27 pi/32 + 3e-3 and the N = 40 value below the N = 20 value | pass (2.651751531 vs exact 2.650718801, gap 1.03e-3; N = 20 gives 2.654277680) |
| G5 reported bodies admissible (slack >= -1e-8) and two evaluations agree (1e-9) | pass (6 bodies; worst slack -5.9e-10; worst split error 4.4e-16) |
| G6 at least three stages and J non-increasing in M | pass (M = 1, 2, 4, 8, 16) |

## Measurements

| stage | best J | below hull | above record | top half-length l | T1 | T2 | acceleration v(1-)/v(0+) at 0 / 45 / 90 deg |
|---|---|---|---|---|---|---|---|
| M = 1 | 2.145187587 | 4e-16 | 5.38e-3 | 0.555271 | 1.265059 | 0.880128 | 1.000 / 1.000 / 1.000 |
| M = 2 | 2.145187587 | 4e-16 | 5.38e-3 | 0.555271 | 1.265059 | 0.880128 | 1.000 / 1.000 / 1.000 |
| M = 4 | 2.143172162 | 2.02e-3 | 3.37e-3 | 0.531380 | 1.335477 | 0.807695 | 2.12 / 1.00 / 1.003 |
| M = 8 | 2.141813198 | 3.37e-3 | 2.01e-3 | 0.528973 | 1.442150 | 0.699663 | 7.05 / 3.26 / 1.009 |
| M = 16 | 2.140864098 | 4.32e-3 | 1.06e-3 | 0.522730 | 1.470030 | 0.670834 | 7.68 / 3.26 / 1.014 |
| M = 8, N = 80 | 2.141788004 | 3.40e-3 | 1.98e-3 | | | | |
| record body (GRADE-ARM18A) | 2.139806 | | | 0.514190 | 1.5519 | 0.5879 | 8.98 / 3.33 / 1.014 |

- Starts agree: at M = 4 all eight starts end within 2.4e-6 of each other, at M = 8 all six within 1.2e-5. The
  M = 16 stage ran from the embedded M = 8 body only and stopped at its 200-iteration cap (first-order residual
  7.3e-5, against 2.5e-8 at M = 4), so it is not converged.
- Refining the best M = 8 body to N = 80 lowered J by only 2.5e-5 (300 iterations, cap reached).
- With M = 1 or 2 no start left the hull (18 and 10 starts); the first gain needs the diagonal directions (M = 4).

## Predictions

| | prediction (before the run) | result |
|---|---|---|
| D1 | all gates pass on the first run (45 %) | held |
| D2 | M = 1 does not beat the hull (60 %) | held (best 2.145187587, the hull at l = 0.555271) |
| D3 | M = 2 beats the hull by at least 1e-4 (50 %) | failed (no gain at all) |
| D4a | best body with M <= 8 has J <= 2.1430 (50 %) | held (2.141813) |
| D4b | some body below the certified record (10 %) | failed (best 1.06e-3 above) |
| D5 | the best body accelerates >= 2 along the axis and <= 1.3 across (65 %) | held (7.68 and 1.014) |
| D6 | M0 (p = t fixed) returns the hull (75 %) | failed: 2.146021 at l = 0.542 |

D6 is an optimiser failure, not a counterexample to Lemma U. With p = t the family contains the hull at
l = 0.555271 (b_0 = l t), which has J = 2.1451876 < 2.146021, so 2.146021 cannot be the family's minimum. SLSQP
reported success after 10 iterations from the l = 0.5 hull, with first-order residual 1.6e-2 (not a KKT
point); the other three starts stopped after 5-6 iterations. Lemma U was already confirmed numerically by arm
19a (GRADE-ARM19A.md). The prediction is graded as failed; no gate or prediction is changed.

## What the best bodies look like

The family moves monotonically from the hull towards the record's anatomy as M grows: the top segment
shortens (0.5553, 0.5314, 0.5290, 0.5227; record 0.5142), T1 rises and T2 falls (the trade measured on the record
in GRADE-ARM18A), the axis fronts accelerate more and more (1, 2.1, 7.1, 7.7; record 9.0) while the fronts
across the axis keep their speed (1.003-1.014; record 1.014). In the M = 16 body (schedules in
arm20a_results.json, measure.M16.best.slopes) the round part shrinks at a slowing rate (slope of p from 1.63
at the base to 0.17) and is gone at t = 0.84; above that height every level set is a centrally symmetric
polygon (a zonotope) shrinking to the top segment. The axis segment grows at a slowing rate (slope 0.63 at the
base, 0.34 near the top). This is the first readable description of how a body below the hull moves: a round
base that turns into a polygon at 84 % of the height.

## What it changes

- The record's basin is reachable by smooth descent from hulls once diagonal directions are allowed.
- The gains per doubling of M are 2.02e-3, 1.36e-3, 0.95e-3 (ratio about 0.70). The record body is symmetric
  under both reflections, so its level sets are limits of members of this family as M grows (NOTE-ARM20 s2). If
  the gains kept shrinking at this ratio the family would reach about 2.1386, below the record. That is an
  extrapolation from three points with an unconverged last stage, not a result. Arm 22a (PREREG-ARM22A.md)
  measures M = 32 and M = 16 at N = 80 directly.

## Limits

One symmetric family, one mesh grading, a local optimiser. Bodies are admissible to 1e-8 in the exact
conditions, not exactly. The values are upper bounds for the infimum only up to that slack; the record stays
the certified 2.13980345235297630, and the proved floor 1.459 is unchanged.
