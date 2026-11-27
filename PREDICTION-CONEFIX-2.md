# Prediction 2 for newton-conefix-v2 (sharper numbers, no pass rule)

Written 2026-11-27 (about 16:30Z), while newton-conefix-v2 was still queued and had produced
**no output**. It only counts as a prediction if this file's commit time is earlier than the
job's results (compete summary / `conefix_results.json`). Made with AI agents working in the
name of MV2 (Munim, Inc.). Licence: CC BY 4.0 (text).

This adds no new pass rule. C0-C4 of PREREG-CONEFIX.md and AMENDMENT-CONEFIX-1.md are
unchanged. It turns the hand expansion of Amendment 1 into concrete numbers, so that the
job's output also tests the expansion.

## From the expansion to numbers

Amendment 1 gives, for one chain interval of half-width `d` centred at rim angle `phi`
(rotated frame, `q = 1 - x0`, `B = (2q/3)(3 y0^2 - q^2)`, chain-point height `h`):

    dJ_i ~ d^3 [ (1 - h) B + 2 q d^2 / (5 h) - 2 d^4 / (35 h^2) ].

For the LZ apex `(a, 0, 1)` and `phi = pi/2 - e`, we have `x0 = a sin e` and `y0 = a cos e`.
So

    q(e) = 1 - a sin e,   B(e) = (2/3) q (3 a^2 cos^2 e - q^2),

with `a = 0.5300674211893`. `B` is negative for `e < 0.1841`, i.e. for `phi > 1.3867`.

Minimising over `h` at fixed `d` gives `h* = d sqrt(2q / (5|B|))`, and at `h*`

    dJ_i ~ d^3 [ B + 2 d sqrt(2 q |B| / 5) - |B| d^2 / (7 q) ].

The chain cannot cross `pi/2`, where the LZ body has its flat face. So for a single interval
`[pi/2 - 2d, pi/2]` we take `e = d` and evaluate by hand:

| d    | phi centre | q      | B        | d^3 [...]   |
|------|------------|--------|----------|-------------|
| 0.05 | 1.5208     | 0.9735 | -0.06939 | -6.6e-6     |
| 0.07 | 1.5008     | 0.9629 | -0.05677 | -1.24e-5    |
| 0.08 | 1.4908     | 0.9576 | -0.05078 | -1.46e-5    |
| 0.09 | 1.4808     | 0.9524 | -0.04500 | -1.57e-5    |
| 0.095| 1.4758     | 0.9497 | -0.04219 | -1.56e-5    |
| 0.10 | 1.4708     | 0.9471 | -0.03943 | -1.50e-5    |

The optimum is near `d = 0.092`.

## Predictions (exploratory)

1. **n = 1 chain.** The best single interval is about `[1.39, pi/2]`: `t_0` lies in
   `[1.33, 1.45]` and `t_1 = pi/2` to within 1e-3. Its point sits at height `h` of about
   0.26 (range 0.13-0.5), so not at the rim. The total gain is `4 dJ` of about
   `-6.3e-5`, and we expect it within a factor of 2, i.e. in `[-1.3e-4, -3e-5]`.
2. **More intervals barely help.** Splitting the arc lowers the cubic leading term (two
   halves give `2 (d/2)^3 = d^3/4`). Every interval below `phi = 1.3867` has `B > 0`. So we
   expect the best `4 dJ` over all `n` to be within 25% of the `n = 1` value. Any chain with
   `n > 1` that does better should keep one dominant interval next to `pi/2`.
3. **What a miss would mean.** If C1 passes but the gain is far outside the factor-2 band,
   the expansion's `h`-correction terms are wrong at this width (d ~ 0.09, h ~ 0.26 is not
   asymptotically small). We would report that rather than adjust the numbers.

## Limits

These are leading-order numbers worked out by hand. They take `B` at the interval centre
and ignore its variation across a 0.18-rad interval, an `O(d^2)` relative effect. Their
only purpose is to be compared with the job's exact 50-digit values.
