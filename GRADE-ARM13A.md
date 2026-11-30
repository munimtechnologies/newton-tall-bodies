# Grade, arm 13a: the sound inradius cell charge on the pi/2-ceiling path

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0. Graded by AI agents working in MV2's name; no human has checked
it. Pre-registration: PREREG-ARM13A.md (commit 9e7ecfbc, release v0.8.0), committed before any code ran.
Raw output: results-arm13a/ (stdout.txt, unittest_lemma_b.txt, arm13a_results.json, COMMIT.txt, exit.txt).
Run on the Dell (Windows, Python 3.11) from commit 9e7ecfbc262aa40d482c5794ea6fce9061f2ca22. Exit code 0.

## Gates (all pass)

| Gate | Result |
|---|---|
| G0 unit tests | **pass**: `Ran 15 tests in 33.178s`, `OK` |
| G1 cone cells finite and <= truth | **pass** (largest excess over truth -1.003e-02, -3.299e-03, -5.297e-04 at N = 10, 20, 40) |
| G2 ceiling cells <= truth and <= (1/N) x per-level bound at t_(k+1) | **pass** at every N (largest excess over the per-level bound -2.368e-02, -7.438e-03, -2.106e-03, -6.383e-04; fine -1.584e-03) |
| G3 fine >= main at N = 40 | **pass** (1.581620967 >= 1.556163767) |

No best kappa sat at an end of the kappa list (kappa_at_edge = 0 in every ceiling run).

## Numbers (copied from SUMMARY)

| Path | N | Settings | Total | True drag |
|---|---|---|---|---|
| cone | 10 / 20 / 40 | main | 2.526273989 / 2.774582392 / 2.937770828 | pi = 3.141592654 |
| ceiling | 10 | main | 1.375402713 | 7 pi^3/96 = 2.260874341 |
| ceiling | 20 | main | 1.492769855 | |
| ceiling | 40 | main | **1.556163767** | |
| ceiling | 80 | main | **1.589292130** | |
| ceiling | 40 | fine | **1.581620967** | |

Reference values: pi/2 = 1.570796327; the per-level bound with the true perimeter, midpoint rule with 400 levels,
1.672711588 (GRADE-INRADIUS.md: 1.672710).

## Predictions

- **P13a-1** (ceiling, N = 40, main > pi/2): **FAILED.** 1.556163767 < 1.570796327, short by 0.0146.
- **P13a-2** (that total >= 1.60): **FAILED.**
- **P13a-3** (10 < 20 < 40): **held** (1.3754 < 1.4928 < 1.5562).
- **P13a-4** (cone, N = 40 >= 0.95 pi = 2.98451): **FAILED** (2.93777, 93.5% of pi).

One of four held. The decisive prediction failed as worded.

## What the failure is, and what it is not

The pre-registration said that if P13a-1 failed, the loss sat in the convexification in w, the free perimeter or
the brackets, and that the fix had to come before any large programme. The run itself already separates part of
this, because two of its sound charges of the same path lie **above** pi/2:

- **Brackets.** Fine settings at the same N = 40 (P-intervals 64, sub-intervals 8, quadrature 320) give
  1.581620967, which is 0.0255 more than main and above pi/2. At least 0.0255 of the main-settings loss at N = 40 is
  bracket loss.
- **Grid.** Main settings at N = 80 give 1.589292130, also above pi/2. The successive gains are 0.1174, 0.0634 and
  0.0331 for each doubling of N, ratios 0.540 and 0.522, close to first order in 1/N.

So the shortfall at N = 40 is discretisation, not a structural ceiling of the cell charge. **This is our reading,
not a graded prediction.** A straight-line fit in 1/N through N = 40 and 80 (main) puts the N -> infinity value of
the main-settings charge near 1.622. That number is an extrapolation, not a bound, and we do not claim it. If it is
roughly right, the part that does not shrink with N (the convexification in w, the free perimeter and the finite
kappa list) costs about 0.05 against the per-level value of 1.6727.

Best kappa sat at 1.0 in every ceiling cell from t = 0.7 to 1.0 at N = 40, and at 0.6 to 0.8 below that. The list
has 0.8, 1.0 and 1.25 near there, so the kappa list may be part of the loss. Arm 13a2 measures this.

## What it means for the three-dimensional programme (arm 13b)

1. **Resolution is the price.** At N = 40 with main settings, the programme would charge the old ceiling path less
   than pi/2, so its value could not pass pi/2. NOTE-ARM13-DESIGN.md planned N = 50 with main-like settings. On the
   1/N fit that gives about 1.569 on this path, still under pi/2. The design as written is under-resolved for the pi/2
   goal.
2. **A nearer goal is in reach.** Our published floor is 1.4179 (GRADE-RUN10.md). The ceiling path already charges
   1.4928 at N = 20, main settings. The ceiling path was the cheapest path of the old programme, but it need not be
   the cheapest of the new one. Even so, a coarse 3D programme (N = 20 to 40) could beat 1.4179 if no other path is
   cheaper. This is the first milestone for arm 13b, and pi/2 is the second.
3. **Cost.** A cell charge takes about 0.7 s in pure Python (29 s for 40 cells). A table over (k, A_j, rho_a, rho_b,
   rho_c) is far too large to fill directly. Two reductions are sound:
   - (a) **Coarse charge table, fine DP.** `cell_bound` is a valid lower bound for every body that satisfies its
     hypotheses (A_lo <= A <= A_hi, the drop range, rho_lo <= rho <= r0 - sigma (t - t_k), every anchor
     r <= rho(s)). Weakening the hypotheses keeps it valid: A_hi and r0 rounded up; A_lo, rho_lo, sigma and the
     anchors' r rounded down; the drop range widened. So a charge computed at a coarse-grid corner is a valid charge
     for every fine state in that box. The argument is that the box's bodies satisfy the corner's hypotheses. It does
     not need the computed value to be monotone in each argument (it is not, in rho_lo, because rho_lo also floors
     rho_up).
   - (b) **Vectorise.** The kappa loop runs over the same nodes for every kappa, so numpy (Dell) or torch (Inspiron,
     Blade GPU) can evaluate it as one array operation.
4. **Before 13b:** arm 13a2 (PREREG-ARM13A2.md) splits the remaining loss into kappa list, free perimeter and
   brackets on the same path, so 13b gets its settings from measurements, not guesses.

## Not claimed

No new floor. This run evaluates two fixed paths, not the minimum over all paths. The 1.622 figure is an
extrapolation. Floats carry a stated relative margin of 1e-9, not interval arithmetic.
