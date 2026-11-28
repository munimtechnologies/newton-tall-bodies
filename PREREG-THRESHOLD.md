# Pre-registration: arm 5 "threshold" (for which ridge lengths is the junction improvable?)

Written 2026-11-28 at about 00:50 UTC, before job_threshold.py has run anywhere. Made with
AI agents working in the name of MV2 (Munim, Inc.). No human expert has checked it yet.
Code Apache-2.0, text CC BY 4.0.

What had been seen when this was written: the AMENDMENT-3 rerun of arms 1-4 was running
(launched 2026-11-27 23:37 UTC; see RUN3-LAUNCH.md). Only arm-3 progress lines (chain sizes
n <= 16) and arm 3's expected test failure had been read. No arm-4 (straddle) output of any
run had been seen.

## Question

Arm 4 (PREREG-STRADDLE.md) improves the Lokutsievskiy-Zelikin (LZ) body where a conical part
meets the flat face, using the hand expansion

    dJ_s = c2 d^2 + c3 d^3 + O(d^4),   c2 = a delta (3a^2/y - 1),
    c3 = 2a^2 y + 4a^2 delta - 2y/3 + 2a^4 delta + 6a^4 delta^2/y + 4a^4 delta^3/y^2.

The construction is local. It only uses the structure at the rim point N = (0, 1): the top
ridge ending at P0 = (+-a, 0, 1), the cones from P0 over the rim next to N, and the flat
face z = 1 - y between them. The validity proof in PREREG-STRADDLE.md holds for every
a <= 0.78 under the same checks (y >= 0.2, which implies y > a tan d for d <= 0.25), for
a body whose conical parts span more than 0.25 rad of rim on each side of N.

Read as a function of the ridge half-length a, the expansion says something sharper than
"LZ is not optimal":

* **Second order.** c2 < 0 for some y < 1 if and only if 3a^2 < 1. For a >= 1/sqrt(3),
  c2 >= 0 for every y in (0, 1].
* **Third order, at the face (delta -> 0).** c3 -> (2/3)(3a^2 - 1). This is also arm 3's
  coefficient B at the rim angle pi/2 (LWZ 2022's third-order construction inside the cone).
  It changes sign at the **same** value.

So, to the orders computed, a cone / flat-face junction of this type is improvable when the
ridge half-length is below 1/sqrt(3) = 0.57735, and the two known local mechanisms both
switch off at that value. LZ's a = 0.53007 (3a^2 = 0.8429) lies below it.

**If it holds, why it matters.** It gives a necessary condition on any optimal body for
Newton's problem at infinite height that has this junction: its ridge half-length must be
at least 1/sqrt(3) (or the junction must look different). LZ's body violates it by 8%.
That points to where a better body must differ, and it is the kind of explicit local
optimality condition that the literature states for finite height (Plakhov,
[arXiv:2203.14235](https://arxiv.org/abs/2203.14235), conditions on ridge singular points)
but, as far as we found, not for this junction at infinite height.

What is not covered: the expansion is not uniform as delta -> 0. Terms such as
`0.4 y^2 d^5 / delta` (arm 3's cone term) matter once delta is of order d^2, and that
regime was not analysed. A finite-size straddle may therefore still gain a little above
1/sqrt(3). T2 measures this directly.

## Job (newton-threshold-v1, outputs in threshold_results.json)

* **T0 (tests):** test_threshold.py passes with no skips.
* **T1 (expansion in a, confirmatory):** for a in {0.45, 0.50, a_LZ, 0.56, 0.57, 1/sqrt(3),
  0.585, 0.60, 0.65} and y in {0.90, 0.95, 0.98}, fit `dJ_s/d^2 = alpha + beta d + gamma d^2`
  exactly through the 50-digit values at d = 0.0005, 0.001, 0.002. Pass if
  `|alpha - c2| <= 1e-3 |c2| + 1e-7` and `|beta - c3| <= 0.02 |c3| + 2e-4` for all 27 pairs.
  The absolute floors are there because c3 crosses zero near a = 0.51 at y = 0.90.
  A fail means the a-dependence of the hand expansion is wrong, and the threshold claim is
  withdrawn.
* **T2 (finite size, measurement):** for a = 0.500, 0.505, ..., 0.650, plus a_LZ and
  1/sqrt(3) and 1/sqrt(3) +- 0.002, find the best straddle:
  * a 140 x 160 grid over d in [0.002, 0.25] and delta in [1e-5, 0.6];
  * Nelder-Mead from the grid's best point;
  * for 3a^2 < 1, also from the asymptotic start (y halfway between 3a^2 and 1, d
    minimising c2 d^2 + c3 d^3).

  Report the 50-digit value and a rigorous 60-digit interval enclosure at a point apex a.
  "Rigorous gain" means that every interval check holds and the upper bound is < 0.

## Predictions (scored, no pass rule)

1. **T1 passes.**
2. **P2:** every a <= 0.57 has a rigorous gain.
3. **P3:** no a >= 1/sqrt(3) + 0.01 has a negative grid value or a rigorous gain. That
   would put the finite-size threshold within 0.01 of 1/sqrt(3). Because of the regime
   above, we rate this at about 50%. If it fails, the largest a with a gain will be reported
   as the finite-size threshold of this construction, and the 1/sqrt(3) statement stays
   limited to second and third order.
4. At a = a_LZ, T2's best straddle should match arm 4's straddle-alone optimum
   (newton-straddle-v1, once graded) to about 1e-10. The two optimisers start differently,
   so this is reported, not required.

## What a result would and would not show

T1 + P2 + P3 together would show: within the straddle family, the LZ-type junction is
improvable exactly when a < 1/sqrt(3) (to grid resolution). That is a statement about one
local construction, not a proof that bodies with a >= 1/sqrt(3) are locally optimal. Other
modifications may still help there. No claim about the global optimum is made.
