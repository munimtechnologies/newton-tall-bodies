# Addendum 1 to PREREG-THRESHOLD.md: the regime delta ~ d^2, by hand

Written 2026-11-28 at about 02:45 UTC. At that point job_threshold.py had **not run anywhere**:
the 2026-11-28 02:00 UTC attempt to launch it never started a thread, and PREREG-THRESHOLD.md
had not reached the public repo yet. Both files are committed together in this commit, along
with this addendum. No output of arm 5 had been seen, and no new output of arms 1-4 had been
read since RUN3-LAUNCH.md. Made with AI agents working in the name of MV2 (Munim, Inc.). No
human expert has checked it. Code Apache-2.0, text CC BY 4.0.

Nothing in PREREG-THRESHOLD.md is changed. Its T0, T1, T2 and predictions P1-P4 stand as
written. This addendum adds one confirmatory test (T3), its own unit tests, and two scored
predictions.

## Why

PREREG-THRESHOLD.md rated P3 ("no gain for a >= 1/sqrt(3) + 0.01") at only about 50%. The
reason was that the fixed-delta expansion `dJ_s = c2 d^2 + c3 d^3 + ...` is not uniform as
`delta -> 0`. Once `delta` is of order `d^2`, terms such as `0.4 y^2 d^5 / delta` are as large
as `d^3`, and that regime had not been worked out.

## The expansion at delta = lambda d^2

Fix `lambda > 0`, put `delta = 1 - y = lambda d^2`, and expand the exact closed form
(PREREG-STRADDLE.md) in `d`. Write `mu = lambda + 1/2`.

* **Apex height.** `h = (delta + y(1 - cos d)) / (1 - a sin d) = mu d^2 (1 + a d) + O(d^4)`.
* **Two triangles on T+-.** The area is `y sin d + a delta - a(1 - cos d)`, the weight is
  `(1 - a sin d)^2`, and the product is
  `d + a(lambda - 5/2) d^2 + (2a^2 - 2a^2 lambda - 1/6 - lambda) d^3 + O(d^4)`.
* **New cone from P.** It equals `(1/h^2) int_0^d (delta + y(1 - cos s))^3 ds`. With
  `s = d u`, this is `d^3 I(lambda) / mu^2 + O(d^4)`, where
  `I(lambda) = int_0^1 (lambda + u^2/2)^3 du = lambda^3 + lambda^2/2 + 3 lambda/20 + 1/56`.
* **Triangle Pi.** `a y^3 / (1 - h)^2 - a = a(1 - lambda) d^2 + 2 a^2 mu d^3 + O(d^4)`.
* **Removed cones.** `int_0^d (1 - a sin s)^3 ds = d - (3a/2) d^2 + a^2 d^3 + O(d^4)`.

The `d` and `d^2` terms cancel identically. The `d^3` coefficient is

    K(lambda) = 2a^2 - 1/6 - lambda + I(lambda) / (lambda + 1/2)^2
              = 2a^2 - 2/3 + g(lambda),     g(lambda) = (2 lambda/5 + 1/7) / (lambda + 1/2)^2.

The simplification uses polynomial division,
`I(lambda) = (lambda + 1/2)^2 (lambda - 1/2) + (2 lambda/5 + 1/7)`.

## Checks against what was already on record

All three were written down before this addendum, in PREREG-STRADDLE.md.

1. **lambda -> infinity.** `K -> 2a^2 - 2/3 = (2/3)(3a^2 - 1)`. This is the `delta -> 0`
   limit of `c3`, and arm 3's coefficient B(pi/2). The first correction, `0.4/lambda`, times
   `d^3` is `0.4 d^5 / delta`. That is the `0.4 y^2 d^5/delta` cone term the straddle
   predictions used.
2. **lambda -> 0.** `K'(0) = 16(1/10 - 1/7) = -24/35 = -0.685714...`. PREREG-STRADDLE.md
   records "the delta-derivative of the d^3 coefficient at lambda = 0 is -0.6857 d", from a
   separate first-order computation at delta = 0. It agrees to all four digits given.
3. **No d^2 term** in this regime, as PREREG-STRADDLE.md also states.

## What it says

`g(lambda) > 0` for every `lambda >= 0`. It is strictly decreasing, because the numerator of
`g'` is `-(2/5) lambda - 3/35 < 0`, and it runs from `g(0) = 4/7` to 0. So:

* **For a >= 1/sqrt(3)**, `K(lambda) > 0` for every `lambda`. Together with `c2 > 0` at fixed delta
  (PREREG-THRESHOLD.md) and `c3 > 0` there, which holds because
  `c3 = (2a^2 - 2/3) y + 4a^2 delta + (positive terms)`, the leading term is positive in every
  small-size regime. These are `delta >> d^2`, `delta ~ d^2` and `delta << d^2`
  (`K(0) = 2a^2 - 2/21 > 0`). The straddle cannot gain at small size in any of them. This is
  formal asymptotics, not a proof, and it says nothing about finite `d` up to 0.25. T2
  measures that case.
* **For a < 1/sqrt(3)**, the regime `delta ~ d^2` gains at third order exactly when
  `lambda > lambda*(a)`. Here `lambda*` is the largest root of
  `(2/3 - 2a^2)(lambda + 1/2)^2 = 2 lambda/5 + 1/7` (regime.lambda_star). For the LZ body
  the hand value is about 3.17.

## T3 (confirmatory): the K(lambda) formula

* **Job:** job_threshold.py, function `t3_regime`. Its outputs are under `"T3"` in
  threshold_results.json.
* **Grid:** a in {0.50, a_LZ, 1/sqrt(3), 0.60} and lambda in {1/16, 1/4, 1, 3, 10}, 20 pairs.
* **Fit:** for each pair, fit `dJ_s/d^3 = K + kappa d + nu d^2` exactly through the 80-digit
  values at `d = 2^-11, 2^-10, 2^-9`, with `delta = lambda d^2`. These inputs are exact in
  binary.
* **Pass:** `|K_fit - K(lambda)| <= 1e-3 |K| + 1e-5` for all 20 pairs.
* **Fail:** a fail means the hand formula is wrong. The paragraph "For a >= 1/sqrt(3)" above
  is then withdrawn, and P3 keeps its original 50% rating.
* **Unit tests:** test_regime.py is run separately as `"T3_tests"`, so arm 5's T0 stays
  exactly the pre-registered test_threshold.py. Its checks are:
  * the two forms of K agree;
  * the large-lambda limit and the 0.4/lambda tail;
  * `K'(0) = -24/35` and `K(0) = 2a^2 - 2/21`;
  * g is positive and decreasing;
  * lambda* is a sign change;
  * three direct 80-digit values at `d = 2^-12`, each within 2%.

## New scored predictions (no pass rule)

* **P5.** T3 passes. Given T3, we now put P3 at about 75%, up from 50%. The asymptotic
  objection is removed, but finite sizes are not covered.
* **P6.** No a >= 1/sqrt(3) in T2's grid has a negative grid value or a rigorous gain. This
  includes 1/sqrt(3) itself and 1/sqrt(3) + 0.002, where `c2 = a delta^2 / y` and `K` are
  both small and positive. We rate it at about 60%. The job reports it as
  `P6_no_negative_grid_point_for_a_ge_A_CRIT`.

T2 also now reports `lambda_at_best = delta/d^2` for each best straddle. This is reported
only and is not graded.

## Files

regime.py, test_regime.py, and job_threshold.py with T3 added. T1, T2 and their code paths
are unchanged except for the extra `lambda_at_best` field.
