# Grade: arm 19a, two-schedule bodies, the power family and the per-length floor C-J

MV2 of Munim, Inc. Graded 2026-12-09. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM19A.md (2026-12-08), corrected by AMENDMENT-19A-1.md
(2026-12-09, written before the main programme produced output). Reasoning: NOTE-ARM19-PERDIRECTION.md.

Run: compete job `newton-arm19a-v2`, 2026-12-09 11:57-12:04 UTC, python 3.12, numpy 2.1.3, scipy 1.14.1, 1 CPU.
`fetch19a.py` downloaded `arm19a.py` from release tag v0.9.18 and printed

    FETCH sha256_expected=d9d4d274842f969370f7c6be118286ef79214a4e1a0048812731b8dc6acad766 MATCH

so the programme that ran is byte for byte the one published with the pre-registration. Output: `results19a/`
(stdout.txt, unittest_arm19a.txt, arm19a_results.json). First run of the main programme; nothing was re-run.

## Gates

| gate | result |
|---|---|
| T0 unit tests (12, including the corrected `test_hull_min`) | pass |
| G1 closed forms of E1-E3 and the hull (1e-12) | pass (E3: T2 = -0.266666666666668, closed form -4/15) |
| G2 piecewise evaluator, convergence, gradient | pass |
| G3 ruffled radial bodies, closed form vs quadrature (1e-9), admissibility at eps = 1/8 | pass |
| G4 power family (q = 1 is the hull, q = 4/3 gives JF, two routes, rho >= 0) | pass |
| G5 dJ/dq at q = 1 against D(l) | pass (largest difference 6.5e-6 at l = 0.8) |
| G6 Lemma U: optimiser with p = t returns the hull | pass (J = 2.145187587, l = 0.555271) |

All gates passed, so every prediction is graded.

## Predictions

| | prediction | result |
|---|---|---|
| D1 | every gate passes | held |
| D2 | two-schedule minimum >= 2.1451876 - 1e-4 (60 %) | held: minimum 2.145187587 at l = 0.555271, the hull itself (difference -8.9e-16) |
| D3 | power family smallest at q = 1, D(l_h) in [0.035, 0.048] | held: q = 1, D(0.555271) = 0.041531 |
| D4 | min over l of JF + T2_hull in [2.05, 2.09] at l in [0.45, 0.60] | held: 2.067789 at l = 0.52 |
| D5 | J - JF(l) - T2_hull(l) >= 0 at every M3 value of l, for both families | **failed** at l = 0.1 and l = 0.2 (two-schedule family) |
| D6 | lowest ruffle k = 3, eps = 1/8, J = 2.625293 | held: 2.625293070 |

## The per-length floor C-J at each top length

C-J says J >= JF(l) + T2_hull(l) for every body whose top is a centred segment of half-length l.

| l | C-J value | best two-schedule J | margin | best power-family J | margin |
|---|---|---|---|---|---|
| 0 (ruffle k = 3) | 2.650719 | 2.625293 | **-0.025426** | | |
| 0.1 | 2.487491 | 2.442660 | **-0.044831** | 2.575835 | +0.088344 |
| 0.2 | 2.316734 | 2.313025 | **-0.003709** | 2.434262 | +0.117529 |
| 0.3 | 2.185331 | 2.224934 | +0.039603 | 2.302976 | +0.117645 |
| 0.4 | 2.102438 | 2.172138 | +0.069701 | 2.204618 | +0.102180 |
| 0.5 | 2.068818 | 2.148243 | +0.079426 | 2.153023 | +0.084206 |
| 0.55 | 2.069654 | 2.145212 | +0.075559 | 2.145257 | +0.075603 |
| 0.6 | 2.081521 | 2.150053 | +0.068532 | 2.150053 | +0.068532 |
| 0.7 | 2.135590 | 2.193330 | +0.057740 | 2.193330 | +0.057740 |
| 0.8 | 2.224875 | 2.274855 | +0.049980 | 2.274855 | +0.049980 |

## Outcome (rule fixed in the pre-registration)

**D5 failed: C-J is refuted as a per-length statement.** Real two-schedule bodies (a disk shrinking while a
segment grows, both exact and admissible) with top half-lengths 0.1 and 0.2 have less drag than JF(l) + T2_hull(l),
by 0.045 and 0.004. Together with the ruffled point-top body of NOTE-ARM19 (l = 0, margin -0.025), the per-length
version is now false on the whole range l <= 0.2 and holds with room (0.04 to 0.08) on every value of l from 0.3 up
that was run. The failure is at short tops, not at "moderate l" as the outcome rule's wording anticipated.

What survives: the global statement. Every body ever evaluated in this repository has J >= 2.1398, well above the
global C-J value min_l [JF + T2_hull] = 2.0678 (at l = 0.52). A proof of "J >= 2.0678 for every body" would lift
the proved floor from 1.459 by 0.61, but it cannot go length by length: it must use that short-top bodies pay for
their short top somewhere else (they all sit above 2.31 here).

Other findings:

1. D2 and Lemma U: with two schedules (one disk, one segment), no starting point led below the segment hull. The
   second schedule p(t) does not help on its own; the record's saving needs directions coupled differently
   (arm 20a, zonoid schedules, tests that).
2. Over the whole power-family grid the smallest J is at q = 1 (the hull at l = 0.56, J = 2.145243). At fixed
   short tops the family does beat the hull of the same length (l = 0.1: 2.575835 against the hull's 2.787), while
   from l = 0.5 up its best member is the hull itself. The printed derivative D(l) of J in q at q = 1 changes sign
   between l = 0.5 (-0.0779) and l = 0.555271 (+0.0415).
3. The l = 0.52 location of the global C-J minimum is close to the hull optimum 0.555, so a global proof would
   have its tight case near the best known bodies.

Nothing here changes the proved floor 1.459 or the certified record 2.13980345235297630.

## Limits

Two exact families and one ruffled family; a local optimiser from a handful of starts. The refutation at l = 0.1
and 0.2 is by explicit admissible bodies whose drag the programme evaluated exactly (closed forms checked in G1),
so it does not depend on the optimiser having found a minimum. The two-schedule values at l = 0.1 to 0.2 are not
claimed to be the best possible at those lengths.
