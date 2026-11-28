# Addendum 2 to PREREG-THRESHOLD.md: how fast the gain vanishes at the threshold

Written 2026-11-28 at about 05:45 UTC. Made with AI agents working in the name of MV2
(Munim, Inc.). No human expert has checked it. Code Apache-2.0, text CC BY 4.0.

**What had been seen when this was written.** job_threshold.py ran once on Inspiron
(2026-11-28, about 02:10-03:05 UTC). The only output this run had read is:

* the job's final summary block (T0, T1, T3_tests and T3 all "pass"; largest a with a
  rigorous gain 0.5753502691896258; smallest a without one 0.5773502691896258; P2, P3 and P6
  true), and
* the five T2 lines for a = 0.630, 0.635, 0.640, 0.645 and 0.650. All five are positive, about
  1.3e-13 to 1.8e-13.

None of the T2 values for a < 0.63 has been read, and neither has any T3 `kappa` value
(`next_coefficient_fitted`). Those are the values the tests below grade.

To be exact about who has seen what: the Inspiron thread quoted all T1, T2 and T3 lines to
MV2's desktop agent, and the agent's full report is stored on MV2's desktop. The agent
writing this addendum received only the last 2,300 or so characters of that report, which
are the lines listed above, and wrote this addendum from the hand expansion alone. This addendum
changes none of the earlier rules. GRADE-THRESHOLD.md grades the earlier tests.

## The d^4 coefficient in the regime delta = lambda d^2

Expanding the exact closed form (PREREG-STRADDLE.md) one order further than Addendum 1, with
`delta = lambda d^2` and `mu = lambda + 1/2`, the `d^4` coefficient of each part is:

* two triangles: `lambda(2a + a^3) + 17a/24 - a^3/2`;
* new cone: `-2a I(lambda)/mu^2`;
* triangle Pi: `a(2a^2 mu - lambda + 2/3)`;
* removed cones: `-(a/8 - a^3/4)`.

The sum, using `I/mu^2 = lambda - 1/2 + g(lambda)` from Addendum 1, is

    dJ_s = K(lambda) d^3 + f4(lambda) d^4 + O(d^5),
    f4(lambda) = a(3a^2 - 1) lambda + 9a/4 + 3a^3/4 - 2a g(lambda).

**Checks against what was already on record.**
1. The term linear in lambda, `a(3a^2 - 1) lambda d^4 = a(3a^2 - 1) delta d^2`, is exactly the
   linear-in-delta part of `c2 = a delta (3a^2/y - 1)` (PREREG-STRADDLE.md, which T1 confirmed
   numerically). The new terms were not fitted to reproduce it.
2. **Parity.** The closed form satisfies `dJ_s(-a, -d) = -dJ_s(a, d)`, so every even power of
   d has a coefficient odd in a. f4 is odd in a.
3. **a = 0.** dJ_s is odd in d when a = 0, so f4 vanishes there. It does.

## The law near the threshold

Write `eps = 1 - 3a^2` (small and positive just below `a = 1/sqrt(3)`). Then:

* the d^2 term is `c2 = a delta (delta - eps)/y`;
* the d^3 term is `c3 = -2 eps/3 + (2a^2 + 2/3 + 2a^4) delta + O(delta^2)`;
* the regular d^4 term is `B = 9a/4 + 3a^3/4`, the large-lambda constant of f4;
* the singular term is `0.4 d^5/delta`, the `0.4/lambda` tail of `g`.

Addendum 1's lambda-structure shows that no other terms enter at this order.

All four terms are of the same size when `delta = t eps` and `d = s eps`. To leading order,
writing `a0 = 1/sqrt(3)`,

    dJ_s = eps^4 F(t, s) + O(eps^5),
    F(t, s) = a0 t(t - 1) s^2 + (14t/9 - 2/3) s^3 + (5 a0/2) s^4 + 0.4 s^5 / t.

The minimum of F, computed by hand and by `regime4.F_star()` (the code's value is
authoritative), is

    F* = -0.00404 at t* = 0.254, s* = 0.232.

**Prediction.** The best straddle gain does not just switch off at `a = 1/sqrt(3)`. It
vanishes like the fourth power of the distance to the threshold:

    min dJ_s = F* (1 - 3a^2)^4  ~  -0.58 (1/sqrt(3) - a)^4,

at `delta ~ 0.254 eps` and `d ~ 0.232 eps`, so `lambda_at_best ~ 4.7/eps`. (The second form
uses `eps ~ 2 sqrt(3)(1/sqrt(3) - a)`.) The gain in drag is `2 min dJ_s`.

## Tests (graded from threshold_results.json by grade_threshold2.py)

* **T4_tests.** `python -m unittest test_regime4` passes with no skips. The tests cover:
  * the three checks above;
  * the range of F*;
  * direct 80-digit values of the exact closed form at `d = 2^-12, 2^-11` (Richardson
    estimate of f4, within `1e-3 |f4| + 1e-4`);
  * the law at `a = 1/sqrt(3) - 0.0005`, at the point `(t*, s*)`, within 5%.
* **T4 (confirmatory).** For all 20 T3 rows, the job's fitted next coefficient `kappa`
  satisfies `|kappa - f4(lambda)| <= 2e-3 |f4| + 5e-4`. The floor allows for the d^6 term,
  which shifts the fit by about `3.3e-6 f6`, and f6 grows like `3a^3 lambda^2`.
  A fail withdraws the f4 formula, and P7 is then reported without interpretation.

## Scored predictions (rated about 65%)

* **P7a.** For the T2 rows at `a = 1/sqrt(3) - 0.002` and `a = 0.575`, the ratio of the best
  50-digit gain to `F* eps^4` lies in [0.90, 1.10].
* **P7b.** The log-log slope of `|best dJ_s|` against eps, between `a = 0.570` and
  `a = 1/sqrt(3) - 0.002`, lies in [3.7, 4.3].
* **P7c.** At `a = 1/sqrt(3) - 0.002`, the best point has `delta/eps` in [0.19, 0.32] and
  `d/eps` in [0.17, 0.29].

The main risk is the optimiser, not the law: Nelder-Mead may stop short of the true minimum
in a flat valley. If that happens, the ratio falls below 1 and the slope moves. The ratio at
every other a below the threshold, including a_LZ (eps = 0.157, where the asymptotics are not
expected to hold), is reported without grading.

## What it would show

T4 plus P7 would turn "improvable iff a < 1/sqrt(3)" into a quantitative statement: the
best local gain of the straddle is `-0.0081 (1 - 3a^2)^4` in drag, to leading order, at a
size proportional to `1 - 3a^2`. It is still a statement about one local construction. It
says nothing about bodies with `a >= 1/sqrt(3)` being optimal.

## Files

regime4.py, test_regime4.py, grade_threshold2.py. Nothing in job_threshold.py or the earlier
files is changed.
