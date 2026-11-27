# Pre-registration: newton-tall-bodies, arm 3 "conefix" (job newton-conefix-v1)

Written 2026-11-27, before this arm had produced any output. The other two arms
(newton-tall-v1, newton-lz-v1) were still waiting for compute and had produced no output
either. Made with AI agents working in the name of MV2 (Munim, Inc.). Licence:
Apache-2.0 (code), CC BY 4.0 (text and data).

## Question

At infinite height, Newton's problem of least resistance is
`J_inf(u) = int_{unit disk} |grad u|^-2 dx`, minimised over concave `u` with `0 <= u <= 1`
(Lokutsievskiy, Wachsmuth & Zelikin, Calc. Var. PDE 61 (2022), arXiv:2009.12128; we
use the concave sign convention). The best published body is the Lokutsievskiy-Zelikin
(LZ) body, with `J_inf = 2.140225047120` (LZ, ESAIM COCV 26 (2020), arXiv:1905.02028;
value as quoted in LWZ 2022, Sec. 6). LWZ prove (Theorem 6 / Corollary 7) that its
conical part is not optimal, so a better body exists. They give no better body and no
estimate of how much better it can be. As of 2026-11-27 we found no publication that
does (searches listed in the article once there is one). Wachsmuth (arXiv:2511.09177)
fixes conical parts only for heights 0.90 to 1.10, where the gains are 1e-7 to 1e-6, and
computes nothing above M = 1.5.

**Wow, if it works:** the first explicit body below 2.140225047120, with a rigorous
interval bound on how much lower it is, and the size of the gap that LWZ's
non-optimality theorem leaves open.

## Construction (exact, no discretisation)

One conical part of the LZ body is the cone with apex `P0 = (a, 0, 1)`,
`a = v'(+0) = 0.5300674211893`, over the rim arc `[pi/2 - 0.296085, pi/2]`. The LZ body
has D_2 symmetry, so there are four congruent conical parts. Pick angles
`1.30 <= t_0 < t_1 < ... < t_n <= pi/2` inside that arc. Write `b(t) = (cos t, sin t)` and
let `T_t` be the plane through `P0` and the rim tangent line at `b(t)`, which is the
cone's tangent plane along the generator to `b(t)`.

* `X_i = b(m_i) / cos(d_i)` is the point where the rim tangent lines at `t_{i-1}` and `t_i`
  meet. Here `m_i` and `d_i` are the mid-angle and half-width of `[t_{i-1}, t_i]`.
* `P_i = P0 + s_i (X_i - P0)` (height `1 - s_i`), with `0 < s_i < smax_i`, so that `|p_i| < 1`.

**Claim.** `conv(LZ body U {P_i and their D_2 images})` has `J_inf = J_LZ + 4 dJ`, with
`dJ` the closed-form expression in `conefix.py`. The conical parts are fixed by tangent
faces and small cones, and nothing else changes.

**Proof sketch.**
1. *Every `T_t` supports the LZ body.* The cone surface lies on the body's boundary, and
   at points inside a generator the only supporting plane is the cone's tangent plane
   `T_t`. Taking limits covers the endpoints.
2. *Each `P_i` lies on `T_{t_{i-1}}` and on `T_{t_i}`.* `T_t` is linear, equals 1 at
   `P0`, and equals 0 at `X_i` when `t = t_{i-1}` or `t = t_i`.
3. *The new points do not break the faces.* For `t` outside `(t_{i-1}, t_i)`,
   `b(t).X_i <= 1`, so `T_t(X_i) >= 0` and `P_i` lies on or below `T_t`. So the face of the
   new body on `T_{t_i}` is `conv(P0, P_i, b(t_i), P_{i+1})`. This is a convex
   quadrilateral, because `P_i` and `P_{i+1}` lie on opposite sides of the line `P0 b(t_i)`.
4. *The small cones are correct.* For `t` in `(t_{i-1}, t_i)`, `T_t(X_i) < 0`, so `P_i` is
   strictly above the cone. Let `Pi` be the plane through `P_i` and the rim tangent at
   `b(t)`. Then `Pi - T_t = c (1 - b(t).x)` with `c > 0`, so `Pi >= T_t` on the disk. By
   step 1, `Pi` is then above the old body, and by step 3 it is above every other `P_j`.
   So the cone from `P_i` over `[t_{i-1}, t_i]` lies on the new boundary.
5. *Tiling.* The triangles `(P0, b_{i-1}, P_i)` and `(P0, P_i, b_i)`, together with the
   cone regions of the `P_i`, tile the old sector between the generators to `b(t_0)` and
   `b(t_n)` exactly. This holds when all of them are positively oriented, which the code
   checks, rigorously in interval arithmetic for the reported bodies. Outside the sector,
   the body is unchanged.
6. *Value.* On `T_t`, `|grad u|^-2 = (1 - a cos t)^2`. A cone with apex `(p, h)` over
   `[ta, tb]` contributes `1/(2 h^2) int (1 - p.b)^3 dt`, a cubic trigonometric
   polynomial integrated in closed form. The four conical parts are disjoint, so their
   changes add up.

The base value `J_LZ` is LZ's published 12-digit number. Our claim is about the change
relative to the LZ body. The apex abscissa `a` enters the interval computation as
`[a - 1e-12, a + 1e-12]`. The chain starts at `t_0 >= 1.30`, which is 0.025 rad inside
the conical arc.

## Method (fixed; code in `conefix.py`, `job_conefix.py`)

* `n` = 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96 and 128 chain points per conical
  part. Each `n` gets three or four L-BFGS-B starts of 90 s each, with central-difference
  gradients on a gap-logit and fraction-logit parametrisation. The starts are uniform on
  the LWZ improvable range, uniform on a wider range, and interpolated from the previous
  `n`.
* The best valid chain is re-evaluated in mpmath at 50 digits and enclosed in
  mpmath interval arithmetic at 40 digits, with all validity conditions checked in
  intervals.
* Independent checks run on the pure cone body `conv(disk U P0)`, where the same
  construction applies:
  * `newton_hull.py`, the exact evaluator of arms 1 and 2, with D_1 symmetry, so the
    change is `2 dJ`;
  * `verify_poly.py`, the rotation-averaged polyhedral Richardson check, which shares no
    code with either evaluator.
* Unit tests (`test_conefix.py`) cover:
  * closed forms against quadrature;
  * three evaluators against each other;
  * tiling;
  * agreement with LWZ's leading-order expansion
    `dJ ~ (1-x0)^{5/2} (4 sqrt2 (1-M1)/3) [3 y0^2 - (1-x0)^2] eps^3`;
  * sign agreement with Theorem 6;
  * the newton_hull difference.

## Predictions and pass rules (graded automatically in `conefix_results.json`)

* **C0 (tests).** All unit tests pass.
* **C1 (headline).** The best chain has a rigorous interval upper bound `dJ < 0`, and all
  interval validity checks pass. So `conv(LZ body U 4n points)` has
  `J_inf < 2.140225047120`, the first explicit body below the LZ value. This is an upper
  bound on the infimum, not a claim of optimality.
* **C2 (size).** `4 |dJ| >= 1e-6`, which is the record margin pre-registered for arm 2.
  Our prior, from LWZ's expansion with a single bump about 0.065 wide near angle 1.48, is
  a gain of order 1e-5 to 1e-4. A gain below 1e-6 would also tell us that arm 2's P1L is
  out of reach for a polygonal start.
* **C3 (cross-checks).** newton_hull agrees with the closed form within `1e-11` on every
  checked body (n = 1, 4, 16, 64 and the best). verify_poly agrees within
  `1e-8 + 1e-3 |dJ|` (n = 1, 4, 16).
* **C4 (exploratory, no pass rule).** We report:
  * the dependence of `dJ` on `n` and its Aitken limit;
  * where the optimal chain sits, compared with the rim angle `~1.3862` where LWZ's
    `Z0` changes sign;
  * whether the optimiser drives the points to the rim (`frac -> 1`).

No outcome of C1 or C2 is predicted beyond the prior stated above.
