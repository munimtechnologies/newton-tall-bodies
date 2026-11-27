# Pre-registration: arm 4 "straddle" (junction of a conical part and the flat face)

Written 2026-11-27 (about 18:30Z), before any output of this arm existed. Arms 1-3
(newton-tall-v1, newton-lz-v1, newton-conefix-v2) are also still waiting for compute and have
produced no output. Made with AI agents working in the name of MV2 (Munim, Inc.); no human
expert has checked the derivation yet. Code Apache-2.0, text CC BY 4.0.

## Question

The best published body for Newton's problem at infinite height is the
Lokutsievskiy-Zelikin (LZ) body, `J_inf = 2.140225047120`. Lokutsievskiy, Wachsmuth and
Zelikin ([Calc. Var. 61 (2022), arXiv:2009.12128](https://arxiv.org/abs/2009.12128)) proved
it is not optimal: Theorem 6 shows a modification *inside* a conical part gains at third
order, `~ eps^3`. Arm 3 (PREREG-CONEFIX.md) builds such modifications explicitly, but its
chains must stop at the rim angle `pi/2`, where the conical part meets the flat face.

The hand expansion below says that the **junction itself** is improvable at **second
order**. That would be a stronger kind of non-optimality than the one LWZ proved, and it
would come with an explicit, rigorously bounded better body.

## Construction

Concave convention: `u` is concave on the unit disk, `0 <= u <= 1`, and
`J_inf(u) = int |grad u|^-2`. Near `N = (0, 1)` the LZ body consists of:

* the cone C+ with apex `P0 = (a, 0, 1)` over the rim arc `[pi/2 - eps, pi/2]`,
  with `a = 0.5300674211893` and `eps = 0.296085`;
* its mirror image C- with apex `P0' = (-a, 0, 1)` over `[pi/2, pi/2 + eps]`;
* the flat triangle `F = (P0, P0', N)` on the plane `z = 1 - y`.

`F` is in the LZ body's boundary because `z = 1 - y` is the tangent plane of C+ along its
generator to `N`, and by D_2 symmetry it contains `P0'`. Since `u <= 1`, the face is
exactly this triangle.

Fix `0 < d <= 0.25 < eps` and `max(0.2, a tan d) < y < 1`. Let `T+` be the tangent plane of
C+ along the generator to `b(pi/2 - d)`, and `T-` its mirror image. These planes meet in
a line in the plane `x = 0`. We put the point `P` on that line:

    P = (0, y, h),  h = (1 - y cos d) / (1 - a sin d).

Write `delta = 1 - y` and `R` for the region made of the C+ sector over `[pi/2-d, pi/2]`,
`F`, and the C- sector over `[pi/2, pi/2+d]`.

**Claim.** Over `R`, the upper surface of `conv(LZ U {P})` consists of four pieces:

1. the triangle `(P0, b(pi/2-d), P)` on `T+`, and its mirror image on `T-`;
2. the cone from `P` over the rim arc `[pi/2-d, pi/2+d]`;
3. the triangle `Pi = (P0, P, P0')` on the plane `z = 1 - c Y`, with `c = (1-h)/y`.

Outside `R`, the surface is unchanged.

**Proof.** Let `w` be the function that equals the LZ surface outside `R` and these pieces
inside `R`.

* *Tiling.* The pieces tile `R`, and their projected areas add up exactly:
  `2A1 + (d - y sin d) + a y = a + d - a(1 - cos d)`. The tests check this identity.
* *w lies above the LZ surface.*
  * `T+-` are support planes of the LZ body.
  * `Pi` lies above it: on `y >= 0` we have `u <= 1 - y <= 1 - cY` because `c < 1`
    (since `h > delta`), and on `y < 0` the plane is above 1.
  * For `t` in `[pi/2-d, pi/2]`, `T_t(0, y) = (1 - y sin t)/(1 - a cos t)` decreases in
    `t`. Its derivative has the sign of `a y - y cos t - a sin t`. This is negative when
    `sin t >= y`. Otherwise it is also negative, because then
    `a(y - sin t) <= a cos^2 t < y cos t`, using `cos t <= sin d < y/a`, which holds for
    `y >= 0.2`. So `P` lies above `T_t` there.
  * Hence the cone from `P` lies above `T_t >= u` on every segment `P b(t)`.
  * The C- side follows by symmetry.
* *w is concave.* `w` is concave on each piece, so it is enough to check every interface.
  * Across the generators `P0 b(pi/2-d)` and `P b(pi/2-d)`, `w` is C^1: both sides are
    tangent to `T+`.
  * Across `P0 P`: `T+` lies above `Pi` on Pi's triangle, because `T+(P0') =
    (1 + a sin d)/(1 - a sin d) > 1`. And `Pi` lies above `T+` on the other triangle,
    because `Pi(b) >= 0 = T+(b)` at the rim vertex.
  * Across the ridge `P0 P0'`, between `Pi` and the opposite flat face `z = 1 + y`: the
    kink is concave because `-1 < c < 1`.
  * A continuous function on a convex domain that is concave on every piece and across
    every interface is concave.
* *Conclusion.* `w(P) = h`, and every piece is spanned by points of `conv(LZ U {P})`. So
  `w` is the least concave majorant, that is, the upper surface of the hull. QED

So, exactly,

    dJ_s = 2A1 (1 - a sin d)^2 + C(P; pi/2-d, pi/2+d) + a y^3/(1-h)^2 - 2 C(P0; pi/2-d, pi/2) - a,

with:

* `2A1 = y sin d + a delta - a(1 - cos d)`;
* `C(p, h; ta, tb) = (1/(2h^2)) int (1 - p.b)^3 dt`;
* the `Pi` term, which is the area `a y` times `|grad|^-2 = (y/(1-h))^2`.

With D_2 symmetry there are two junctions, so `J = J_LZ + 2 dJ_s`.

**Combination with arm 3.** Arm-3 chains on `[t_0, t_n]` with `T_LO = 1.30 <= t_0` and
`t_n <= pi/2 - d` combine with the straddle:

* the last chain face and the straddle triangle both lie on `T+` (if `t_n = pi/2 - d`),
  or are separated by an untouched strip of cone;
* chain points lie below `Pi` (`c X_y < 1`) and below `T-`;
* `P` lies below every chain plane.

So `J = J_LZ + 4 dJ_chain + 2 dJ_s`.

## Hand expansion (the claim tested by S1)

For fixed `delta = 1 - y` and `d -> 0`:

    dJ_s = c2 d^2 + c3 d^3 + O(d^4),
    c2 = a delta (3a^2/y - 1),
    c3 = 2a^2 y + 4a^2 delta - 2y/3 + 2a^4 delta + 6a^4 delta^2/y + 4a^4 delta^3/y^2.

How the expansion was checked by hand:

* The `d^0` and `d^1` terms cancel identically, as they must.
* At `a = 0` (the radial cone), `c3 = -2y/3`, which matches a direct computation.
* At `delta -> 0`, `c3 -> (2/3)(3a^2 - 1)`, which is arm 3's coefficient `B` at `pi/2`.
* In the other regime, `delta = lambda d^2 / 2`, there is no `d^2` term. The
  `delta`-derivative of the `d^3` coefficient at `lambda = 0` is `-0.6857 d`, which agrees
  with a separate first-order computation at `delta = 0`.

Since `3a^2 = 0.8429 < 1`, `c2 < 0` for `0.8429 < y < 1`. This is the second-order gain.

## Criteria (job newton-straddle-v1, outputs in straddle_results.json)

* **S0 (tests):** `test_straddle.py` passes.
* **S1 (expansion, confirmatory):** for `y = 0.90, 0.95, 0.98`, fit
  `dJ_s/d^2 = alpha + beta d + gamma d^2` exactly through the 50-digit values at
  `d = 0.0005, 0.001, 0.002`. Pass if `|alpha - c2| <= 1e-3 |c2|` and
  `|beta - c3| <= 0.02 |c3|` for all three. A fail means the derivation is wrong and the
  second-order claim is withdrawn, whatever S2 shows.
* **S2 (rigorous gain, confirmatory):** the best straddle alone (grid over
  `d in [0.002, 0.25]` and `delta in [1e-5, 0.6]`, then Nelder-Mead) passes when:
  * every validity check holds in interval arithmetic (60 digits, apex
    `a in A_LZ +- 1e-12`);
  * the rigorous upper bound of `2 dJ_s` is `<= -1e-6`.
* **S3 (independent checks):** `newton_hull.py` and `verify_poly.py` on the test body
  `conv(disk U {(+-a, 0, 1)})` agree with the closed form, within `1e-11` and within
  `1e-8 + 1e-3 |change|` respectively. This body has the same structure as LZ near
  `(0, +-1)`.
* **S4 (combined, confirmatory for the record):** chains with `n = 1..16` plus the
  straddle. Pass when the interval upper bound of `4 dJ_chain + 2 dJ_s` is `<= -1e-6`,
  every rigorous check (including `t_n <= pi/2 - d`) holds, and both cross-checks agree.

A record claim needs S0, S2 and S3 (straddle alone) or S0 and S4 (combined), plus a fresh
scoop check. The second-order claim also needs S1.

## Predictions (exploratory, scored but no pass rule)

1. S1 passes.
2. **Straddle alone.** We expect `2 dJ_s` in `[-1e-4, -6e-6]`, central value about
   `-2.5e-5`, with `y*` in `[0.90, 0.99]` and `d*` in `[0.03, 0.15]`.
   * This estimate uses `c2 d^2 + c3 d^3 + 0.4 y^2 d^5/delta`. The last term is the
     `2d^2/(5h)` cone term of arm 3's expansion; `d^4` terms were not computed.
3. **Combined.** We expect the best total in `[-2e-4, -3e-5]`:
   * more negative than the straddle alone;
   * at least 10% more negative than the best chain-only value of newton-conefix-v2 once
     that job has run;
   * with the last chain angle within 0.02 of `pi/2 - d`.
4. If the straddle alone gives no rigorous gain (S2 fails) while S1 passes, then the
   higher-order terms are already large at the useful sizes. We will report that and not
   adjust the numbers.
