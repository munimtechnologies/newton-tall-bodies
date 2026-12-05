# Pre-registration, arm 14: where does the gap between the floor 1.459 and the record body 2.1398 live?

MV2 of Munim, Inc., 2026-12-05. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name; **no
human expert has checked it.** Written before any output of `gap_anatomy.py` exists (the code has never been run;
it was desk-checked only). Plan and reasoning: NOTE-GAP-ANATOMY.md.

## Question

For the certified record body (hull of the unit disk and the 150 points of `results3/newton-lz-v1/runs/lz-free-s0.json`,
D_2 symmetric, J = 2.13980345235297630), the proof chain of the floor is

  J = int F_t dt  >=  H = int w^3/P^2 dt  >=  C = int w^3 / min(U(A), t w + 2A)^2 dt  >=  1.459 (min over area paths),

with the body's own level sets S_t = {u >= t}: area A(t), perimeter P(t), w = -A'(t) = int v dS, v the normal speed of
the level line (1 / |grad u|), U the Bogosel Pmax bound (coupled_bound.py `pmax_upper`, assumes arXiv:2402.05648 Thm 6).
For a real body the frame step is an equality (J = int int v^3 dS dt by the coarea formula), so the gap
J - 1.459 splits exactly into three losses:

* Hoelder loss J - H (boundary speed not constant along the level line);
* perimeter-bound loss H - C (true perimeter below the bound U / t w + 2A, on the body's own area path);
* path loss C - 1.459 (the body's own area path is not the adversary's cheapest path).

Which of the three is largest decides the next inequality (NOTE-GAP-ANATOMY.md, "research ideas after arm 14").

## Method (gap_anatomy.py)

Exact support-function level sets: h_t(n) is the upper concave envelope at height t of the points (0, 1) and
(z_i, n . p_i), so v(n) = -dh_t/dt exactly (piecewise constant in t). Each S_t is represented by its circumscribed
polygon with K equal-angle normals (edge lengths l_k = (h_{k-1} + h_{k+1} - 2 h_k cos d)/sin d, A = sum h_k l_k / 2,
P = sum l_k, w = sum v_k l_k, F_t = sum v_k^3 l_k), integrated over Nt midpoint levels. Two grids: (K, Nt) =
(8192, 2000) and (32768, 8000); the finer one is the result. Also reported: C with the elementary U = min(4 + 2A, 2 pi),
C with the coupling only, and the lemma term int 2 m V dt (m = w/P, V = sum (v - m)^2 l; F_t - H_t >= 2 m V_t).
Controls: the cone u = 1 - |x| (J = pi, F = H) and the offset-apex cone (apex (0.4, 0, 1): J = pi (1 + 1.5 a^2), lemma
term pi a^2 exactly).

## Gates (a failed gate means no claim; fix the way it runs, never the gate)

* K0: `python -m unittest -v test_gap_anatomy` passes at the same commit.
* G1: |J(32768, 8000) - 2.13980345235| <= 1e-3.  G2: |int w dt - pi| <= 5e-4.
* G3a: F_t >= H_t at every level (relative -1e-8); G3b: P <= t w + 2A at every level (relative 1e-4);
  G3c: P <= U_bogosel(A) at every level (relative 1e-5).
* G4a-d: cone J = pi within 1e-3, J/H = 1 within 1e-6; offset apex J exact within 1e-3, lemma term exact within 0.2 %.
* G5: C_bogosel (record path) >= 1.459 - 1e-3 (a rigorous floor cannot exceed a path's cost).
* G6: 150 images, maximum height 1.  G7: |J(fine) - J(coarse)| <= 2e-3.

## Outcome rule (on the fine grid, all gates passed)

gap = J - 1.459, shares s_H = (J - H)/gap, s_P = (H - C_bogosel)/gap, s_A = (C_bogosel - 1.459)/gap (they sum to 1).
Lead = the largest share. Next step per lead:

* **hoelder**: build a level-line inequality that sees the speed variance (lemma term). If lemma capture
  (int 2mV)/(J - H) >= 0.5 the lemma alone is worth chasing; if below 0.5 a stronger variance form is needed.
* **perimeter**: a sharper perimeter-area-time inequality for level sets of concave functions.
* **path**: richer shape state for the dynamic programme (width, support values, touching arc).

## Predictions (probabilities fixed now)

* A1: every gate passes (75 %).
* A2: lead = hoelder 45 %, path 35 %, perimeter 20 %.
* A3: C_bogosel on the record path lies in [1.5, 1.9] (70 %).
* A4: Hoelder share s_H >= 0.25 (60 %).
* A5: lemma capture >= 0.5 (65 %).
* A6: J - H > 0.1 (80 %).
* A7: C_elementary within 0.02 of C_bogosel (70 %).

## Compete job

`newton-arm14-v1`: runner `run_arm14.py` (fetches run_from_repo.py at main, adds plan arm14: K0 tests, then
`gap_anatomy.py`), one CPU, 2 GB, 120 minutes. Results to `results14/`, graded in GRADE-ARM14.md.

## Limits

An elementary measurement on one body, not a bound. The Bogosel-based C assumes an arXiv preprint. The circumscribed
polygons carry an O((2 pi / K)^2) error and the midpoint rule an O(dt) error at the kinks of v(t); gates G1, G2, G7 bound
their effect on J. Nothing here changes the proved floor 1.459.
