# Pre-registration, arm 15: can moment information see the record body's Hoelder loss?

MV2 of Munim, Inc., 2026-12-05. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name; **no
human expert has checked it.** Written before any output of `moment_variance.py` exists (the code has never been
run; it was desk-checked only). It runs on the same record body as arm 14 (PREREG-ARM14.md) and does not depend on
arm 14's outcome; arm 14's lead decides the main next step, arm 15 measures one candidate tool for the Hoelder step.

## Why

The floor 1.459 (infinite height) comes from J = int int v^3 dS dt >= int w^3/P^2 dt (Hoelder on each level line)
followed by perimeter bounds and a minimisation over area paths. The Hoelder step is tight only when the level line
moves with constant normal speed v. The proved lemma F_t - H_t >= 2 m V_t (m = w/P, V_t = int (v - m)^2 dS, needs
v >= 0) turns speed variance into extra cost, but a dynamic programme can only use it if V_t can be bounded from below
by quantities the programme can carry. This arm measures a new candidate for such a bound.

## The inequality (new; a short exact argument)

For a test function g on the plane, the transport identity for the shrinking level sets gives
-d/dt int_{S_t} g dx = int_{dS_t} g v dS. Since int (v - m) dS = 0, with g_bar the mean of g on the level line,

  b_g = int (v - m)(g - g_bar) dS = -d/dt int_{S_t} g dx - m int_{dS_t} g dS.

For a family g_1..g_n with boundary Gram matrix R_ij = int (g_i - g_bar_i)(g_j - g_bar_j) dS, Cauchy-Schwarz
(orthogonal projection of v - m onto the span of the g_i - g_bar_i in L^2(dS)) gives

  V_t >= B_t := b^T R^+ b,   hence   F_t >= w^3/P^2 + 2 m B_t.

b involves only the time derivatives of area moments and boundary moments. Exact checks: for the cone (level sets
concentric disks) b = 0 and V = 0; for the offset-apex cone (apex (a, 0, 1); level sets disks of radius 1 - t centred
at (a t, 0); v - m = -a cos theta) the span of {|x|^2} already contains v - m for t > 0, so B_t = V_t exactly.

Families: **G1** = {|x|^2} (polar moment about the disk centre); **G2** = {x, y, x^2, xy, y^2} (all degree 1-2,
translation invariant); **G4** = all 14 monomials of degree 1-4. Nested spans, so B_G1 <= B_G2 <= B_G4 <= V_t.

Prior work: searches on 2026-12-05 (web, arXiv listing via search: "Newton problem minimal resistance lower bound level
sets speed variance moment inequality"; "minimal resistance Newton lower bound infinite height convex body arXiv")
found no lower-bound method for this problem other than MV2's own (closest: Lokutsievskiy, Wachsmuth & Zelikin,
arXiv:2009.12128, which defines the infinite-height problem; Wachsmuth, arXiv:2511.09177, upper bounds only). No
speed-variance or moment inequality for it was found.

## Method (moment_variance.py)

Record body and level sets exactly as arm 14 (hull of the unit disk and the 150 points of
`results3/newton-lz-v1/runs/lz-free-s0.json`; support functions from upper concave envelopes; circumscribed polygons
with K normals). Every edge carries a 5-point Gauss-Legendre rule, so all integrals of polynomials of degree <= 9
along edges are exact for the polygon; v is constant on each edge; Nt midpoint levels. G2 and G4 are evaluated as
monomials in whitened boundary coordinates (centred, principal axes, unit variance per level): the same polynomial
spans, so the same bounds, with well-conditioned Gram matrices on thin level sets; eigenvalues below 1e-12 of the
largest are dropped (that can only lower B, so the bound stays valid). A degenerate level (boundary covariance
ratio below 1e-20) uses B_G2 = B_G4 = B_G1. Grids (K, Nt) = (4096, 2000)
and (8192, 4000); the finer one is the result. Reported: J, H, LEM = int 2 m V dt, MOM_k = int 2 m B_Gk dt, the
captures MOM_k / LEM and MOM_k / (J - H), per-bin tables (20 bins in t), and the polar-moment transport identity
int (int v |x|^2 dS) dt = J0(0) - J0(zmax).

## Gates (a failed gate means no claim; fix the way it runs, never the gate)

* K0: `python -m unittest -v test_moment_variance` passes at the same commit (includes agreement with arm 14's
  `gap_anatomy.py` on J, H and LEM for a test body, the exact square moments, and the cone / offset-apex controls).
* M1: |J(8192, 4000) - 2.13980345235| <= 2e-3.  M2: |int w dt - pi| <= 1e-3.
* M3: polar-moment identity error <= 2e-3 on both grids.
* M4: B_G1 <= B_G2 <= B_G4 <= V_t at every level on both grids and in both controls (tolerance 1e-9 (1 + V), 1e-6 rel).
* M5: cone: |J - pi| <= 2e-3, LEM and MOM_G4 <= 1e-9.  M6: offset apex a = 0.4: LEM within 0.2 % of pi a^2 and every
  capture MOM_k / LEM within 1e-3 of 1.
* M7: |J(fine) - J(coarse)| <= 2e-3 and |MOM_G2(fine) - MOM_G2(coarse)| <= 0.01 LEM + 1e-4.

## Predictions (probabilities fixed now)

* B1: every gate passes (70 %).
* B2: capture of the lemma by G1 (MOM_G1 / LEM) >= 0.25 (55 %).
* B3: MOM_G2 / LEM >= 0.5 (55 %).
* B4: MOM_G4 / LEM >= 0.75 (50 %).
* B5: MOM_G2 / (J - H) >= 0.25 (45 %).
* B6: more than half of MOM_G2 comes from levels t >= 0.5 (60 %).

## Decision rule (fine grid, all gates passed)

* MOM_G2 / (J - H) >= 0.25: moments are worth a programme. Next: prove bounds on the boundary moments
  int_{dS_t} g dS and on R in terms of a moment state (A, second moments), then pre-register a small-grid relaxation
  with that state (arm 16).
* MOM_G2 / (J - H) < 0.10 and MOM_G4 / (J - H) < 0.20: the moment route is a dead end for the Hoelder step; record it.
* Otherwise: look at where (which t-bins) the uncaptured variance sits before choosing.

## Limits

A measurement on one body, not a bound. Even full capture on the record body would not by itself raise the floor:
a floor must hold for every body using only what the programme carries, and int_{dS_t} g dS is a boundary quantity
that still needs its own bound. The circumscribed polygons carry an O((2 pi / K)^2) error and the midpoint rule an
O(dt) error at kinks of v(t); gates M1, M3 and M7 bound their effect. Nothing here changes the proved floor 1.459.

## Run

Runner `run_arm15.py` (fetches run_from_repo.py at main, adds plan arm15 in memory: K0 tests, then
`moment_variance.py`). First home: MV2's Inspiron queue 1205 (single thread, after arm 14); results to `results15/`,
graded in GRADE-ARM15.md.
