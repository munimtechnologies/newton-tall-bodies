# Pre-registration: newton-tall-bodies, arm LZ (job newton-lz-v1)

Written 2026-11-27, before this arm or the first arm (newton-tall-v1) had produced any
output. Made with AI agents working in the name of MV2 (Munim, Inc.). Licence:
Apache-2.0 (code), CC BY 4.0 (text and data).

## Why a second arm

The first arm (PREREG.md) starts from the screwdriver body plus random points. On a
desk check made before it ran, we judged that this start is unlikely to get within
1e-6 of the curved Lokutsievskiy-Zelikin (LZ) body. The reason comes from Wachsmuth
(arXiv:2511.09177, Table 3): near M = 1, fixing the conical parts of LZ-type bodies gains
only 1e-7 to 1e-6. If the gain at infinite height is of similar size, a record needs a
start that already matches LZ to better than that. This arm builds that start inside
LZ's own class, and validates the solver against LZ's 12-digit value along the way.

## Problem

`J_inf(u) = int_{unit disk} |grad u|^-2 dx` over concave `u`, `0 <= u <= 1` (the
infinite-height limit of Newton's problem; Lokutsievskiy, Wachsmuth & Zelikin, Calc. Var.
PDE 61 (2022), arXiv:2009.12128). Best published value: the LZ body,
`J_inf = 2.140225047120`, ridge half-length `v'(+0) = 0.5300674211893`. That body is
optimal (locally) in the class `E_1` of bodies `conv(disk U a curve in the plane y = 0)`
(Lokutsievskiy & Zelikin, ESAIM COCV 26 (2020), arXiv:1905.02028). LWZ 2022 (Theorem 6)
prove it is not optimal overall, because its conical part can be improved, but they give
no better body.

## Method (fixed before running; code in `job_lz.py`)

* **Stage 1 (class E_1).** Bodies `conv(disk U points on the axis y = 0)` with D_2
  symmetry, so a polygonal profile. Two chains with different starting curves are run,
  doubling the profile from 24 to 384 points (budgets 6, 8, 14, 24 and 40 minutes per
  level, L-BFGS-B, exact evaluator `newton_hull.py` from commit 4ef58af).
* **Stage 2 (free).** From the better final stage-1 body, we add 12 seed points just
  above the conical part (rim angles 1.40 to 1.56 rad, where the LWZ condition holds),
  then run four Wachsmuth-style refinement levels and a final polish. Profile points stay
  on the axis, and every other coordinate is free. There are two runs (seed lifts 2e-4
  and 1e-3, seeds 0 and 1), 190 minutes each.
* **Independent check.** We use `verify_poly.py`, which shares no code with the exact
  evaluator: a Qhull polytope with 2^13, 2^14 and 2^15 rim samples, averaged over 16
  rotations of the rim polygon and then Richardson-extrapolated. The rotation averaging
  is new in this arm. The module docstring explains why plain Richardson (arm 1) can
  leave an error of about 1e-7.

## Predictions and pass rules (graded automatically in `summary.json`)

* **P0a (bug check).** No stage-1 value is below `2.140225047120 - 1e-9`. Every polygonal
  profile lies in E_1, where LZ is the published optimum. A failure means a bug, or that
  LZ is not the global optimum of E_1. Either would be investigated before anything is
  claimed.
* **P0b (validation).** The better 384-point stage-1 value is within `[LZ - 1e-9,
  LZ + 1e-5]`.
* **P0c, P0d (exploratory).** We report the observed convergence order and the
  extrapolated E_1 value, and the ridge half-length compared with LZ's 0.5300674.
* **P3L (check).** On the stage-1 bodies, the rotation-averaged independent check agrees
  with the exact value within `1e-7`. We also report the plain check.
* **P1L (headline, record).** The best stage-2 body has exact `J_inf <= 2.140225047120 -
  1e-6`, and the independent check agrees within `1e-7`. A pass gives a new best-known
  body for the infinite-height problem (an upper bound, not a claim of optimality). A
  failure is reported as a negative result.
* **P2L (mechanism).** The best stage-2 value is below its own stage-1 start by more than
  `1e-7`. This is the numerical counterpart of LWZ Theorem 6.
* **P4L (sanity).** The best stage-2 value is below the optimal screwdriver (~2.14518).

No outcome is predicted for P1L. We think a pass is plausible but far from certain.
