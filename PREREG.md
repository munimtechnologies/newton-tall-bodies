# Pre-registration: newton-tall-bodies v1

Written 2026-11-26, before any optimisation was run. Made with AI agents working in
the name of MV2 (Munim, Inc.). Licence: Apache-2.0 (code), CC BY 4.0 (text and data).

## Question

Newton's problem of least resistance (1687) asks for the convex body of given height
`M` over the unit disk with the least drag in Newton's impact model (the model used for
hypersonic noses). Newton solved it among bodies of revolution. Brock, Ferone and Kawohl
(1996) showed that bodies without rotational symmetry do better, and the true optimum is
still unknown.

Closest prior work, checked 2026-11-26:

* G. Wachsmuth, *The numerical solution of Newton's problem of least resistance*, Math.
  Program. 147 (2014) 331-350. A structural conjecture and high-accuracy values for
  `M <= 1.5`.
* L. Lokutsievskiy, G. Wachsmuth, M. Zelikin, *Non-optimality of conical parts ...
  and the limiting case of infinite height*, Calc. Var. PDE 61 (2022), arXiv:2009.12128.
  They introduce the infinite-height limit problem
  `J_inf(u) = int |grad u|^-2 dx` over concave `u` with `0 <= u <= 1` on the unit disk.
  They report the "screwdriver" body (~2.145) and the Lokutsievskiy-Zelikin limit body
  `J_inf ~ 2.140225047120`, and they prove that this body is **not** optimal because its
  conical part can be improved. They give no better body and no value from their own
  numerics ("might appear elsewhere").
* G. Wachsmuth, *New numerical solutions to Newton's problem of least resistance via a
  convex hull approach*, arXiv:2511.09177 (Nov 2025). Convex-hull bodies for
  M = 0.7, 0.9, 1.0, 1.5 and M in [0.9, 1.1]. It states that heights above about 1.5 remain
  open, and computes nothing above M = 1.5 and nothing for `J_inf`.
* L. Lokutsievskiy, M. Zelikin, ESAIM: COCV 26 (2020), arXiv:1905.02028: analytic optimum
  in a restricted class of bodies, where M = 1.5 agrees with numerics to about 1%.

A search on 2026-11-26 (arXiv, Google Scholar, Springer, general web; queries listed in
the study notes) found no published body with `J_inf < 2.140225047120` and no
high-accuracy optimum for M > 1.5.

## Method (fixed before running)

Bodies are `conv(disk x {0} U {P_i})` with D_k symmetry. Their resistance is computed
**exactly** (up to floating point and Gauss-Legendre quadrature of smooth integrands)
from three kinds of piece: point triangles, rim triangles and cones (`newton_hull.py`).
Every such body is admissible, so each value is an upper bound on the optimum. Points
are optimised with L-BFGS-B, using autograd gradients and Wachsmuth-style refinement
(points added just above the boundary). Each final body is re-checked by an independent
polyhedral evaluator (Qhull with 2^13..2^15 rim samples, Richardson-extrapolated) that
shares no envelope, rim-triangle or cone code with the exact evaluator. Runs and budgets
are fixed in `job.py` (`RUNS`, `LEVELS`).

## Predictions and pass rules (graded automatically in `summary.json`)

* **P1 (headline, record).** The best `J_inf` body found has value
  `<= 2.140225047120 - 1e-6`, and the independent check agrees with the exact value within
  `1e-7`. Pass means a new best-known body for the infinite-height Newton problem.
  Fail is reported as a negative result.
* **P2 (sanity).** The best `J_inf` value is below the optimal screwdriver
  `pi - 4a + 3 pi a^2/2 - 4a^3/3` at `a = (3 pi - sqrt(9 pi^2 - 64))/8` (about 2.14518).
* **P3 (validation against Wachsmuth 2025).** At M = 1.0 (k = 3) and M = 1.5 (k = 2), our
  best value is within `1e-4` of Wachsmuth's restricted values 1.137729313 and
  0.699881606. Failing P3 means the optimiser is too weak, and P1 must then be read with
  that in mind.
* **P4 (tall bodies, new measurements).** For M = 2, 3, 5 (k = 2), `M^2 J(M)` increases with
  M and stays below the best `J_inf` found (as `J_M <= J_inf` for every body).
* **P5 (symmetry, exploratory).** We report whether one mirror plane (k = 1) beats two
  (k = 2) by more than `1e-5` for `J_inf`. No direction is predicted.

## What would count as a result

A body (explicit point list, in the results) whose exactly computed `J_inf` is below
2.140225047120 is a new best-known upper bound for the infinite-height problem. It is not
a claim to have found the optimum. Values for M = 2, 3, 5 are reported as the first
high-accuracy upper bounds we know of at those heights, together with their limits.
