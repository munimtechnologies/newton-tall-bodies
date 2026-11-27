# Amendment 1 to PREREG-CONEFIX.md (job newton-conefix-v2 replaces newton-conefix-v1)

Written 2026-11-27, about two hours after PREREG-CONEFIX.md. Job newton-conefix-v1 was
still waiting for compute and had produced **no output**, so nothing below was informed
by results. Made with AI agents working in the name of MV2 (Munim, Inc.). Licence:
Apache-2.0 (code), CC BY 4.0 (text).

## Why

A desk check of v1 found a precision problem in the code. The construction and the
proof are unaffected.

1. **Float cancellation in the optimiser's objective.** In v1 the cone piece of each
   chain point was evaluated as `(G(t_i) - G(t_{i-1})) / (2 h_i^2)`, where `G` is the
   closed-form antiderivative of `(1 - p.b)^3`. Its terms are O(1), so the rounding
   error is about `1e-15 / h_i^2`.
   - For points near the rim, `h_i` can be as small as about `d_i^2` (with `d_i` the
     half-width of the interval). With `d = 0.008` (n = 16) the noise is then about 1e-6.
     That is as large as the whole expected gain for that `n`.
   - L-BFGS-B records the best value it ever evaluates, including line-search trial
     points. So it could have selected a chain whose low value was rounding noise.
   - v1 then used the same float formula to pick the best chain, to compute C2's
     `4 dJ`, and as the reference value for C3's 1e-11 newton_hull comparison.
   - The likely failures were therefore a false C2, a spuriously failed C3, and a C1
     computed on a noise-selected chain.
2. **Interval dependency blow-up.** v1 put the apex interval `a +- 1e-12` straight into
   the same closed form. Interval arithmetic does not cancel the two endpoint evaluations
   of `G`, so the enclosure width was about `1e-12 / h_i` per piece. That could hide a
   real improvement for chains with small `h`.

## What changed (code)

* `delta_vec` (the float objective) now integrates each cone piece by 16-point
  Gauss-Legendre quadrature on the cancellation-free integrand
  `1 - p_i.b(t) = h_i g(t) + s_i k(t)`, where:
  - `g(t) = 1 - p0.b(t)`;
  - `k(t) = -2 sin((t - t_{i-1})/2) sin((t_i - t)/2) / cos d_i`;
  - `h_i = (1 - smax_i) + smax_i (1 - frac_i)`, with `1 - smax_i = tan^2 d_i / (|v|^2 (1 + smax_i) + 2 p0.v)`
    exact in closed form, and `1 - frac_i` passed separately from the logit.
* Every value that is reported, selects a chain or feeds a grading rule is now the
  50-digit mpmath closed form (`mp_value`), where the cancellation is harmless. The
  optimiser's float value is reported only as a diagnostic, along with how far the v1
  float closed form is from the 50-digit value.
* **Rigorous enclosure.** For fixed `(t, s)`, `dJ` is an exact cubic polynomial in the
  apex abscissa `a`:
  - `P_i` is affine in `a`, the triangle areas are affine, the weights are quadratic and
    the cone terms are cubic. A new unit test checks that the fourth difference vanishes.
  - `interval_enclosure` evaluates `dJ` at the midpoint `a_c` in interval arithmetic at
    60 digits.
  - It gets the exact cubic coefficients from interval values at `a_c + k 2^-12`
    (k = -1, 0, 1, 2).
  - It encloses `dJ` over `|a - a_c| <= 1e-12` as `dJ(a_c) +- (|c1| r + |c2| r^2 + |c3| r^3)`,
    using exact binary arithmetic.
  - The validity checks still use the full apex interval.
* An interval enclosure is computed for **every** `n`, not only the best chain and n = 1.
* **Search box:** gap logits are bounded at +-6 (v1: +-12) and fraction logits at +-20
  (v1: +-25). With these bounds every `h_i` is at least about 2e-9 and every interval
  stays wide enough for the interval checks.
* **Tests** (`test_conefix.py`):
  - New: the stable evaluator against 50 digits with points within `1 - frac = 1e-9` of
    the rim; `1 - smax` against 50 digits; the exact cubic dependence on `a`; and the
    apex-range enclosure containing point values.
  - Changed: the float-versus-mpmath tolerance is 1e-14 for the stable evaluator and
    1e-11 for the plain float closed form (v1: 1e-15 for both). The quadrature tolerance
    for the closed form with `h` down to 0.05 is now 1e-12 relative (v1: 1e-13).
    Both v1 tolerances were tighter than the closed form can reach in floats.

## What changed (pass rules)

* **C0, C1, C3:** unchanged, but evaluated with the 50-digit values described above.
* **C2 is stricter.** It now also requires the rigorous interval upper bound of `4 dJ`
  to be `<= -1e-6`, and C1 to pass.
* **C4 (exploratory):** it adds the rigorous upper bound for every `n` and the smallest
  `h_i` of the best chain.

## A prediction added before any output (exploratory, no pass rule)

An expansion we derived by hand on 2026-11-27 covers one interval of half-width `d`
centred at rim angle `phi`. Write `q = 1 - x0`, `B = (2q/3)(3 y0^2 - q^2)` in the rotated
frame, and `h` for the height of the chain point. Then

`dJ_i ~ d^3 [ (1 - h) B + 2 q d^2 / (5 h) - 2 d^4 / (35 h^2) ]`.

For large `h` this reduces to LWZ's leading term. Two consequences:

* The optimum is at `h ~ d sqrt(2q / (5|B|))`, roughly 3d near `phi = 1.48`. So we expect
  the optimiser **not** to drive the points to the rim: `max_frac` should stay well below
  `1 - 1e-3`.
* `B` is most negative at `phi = pi/2` (B ~ -0.105) and changes sign at `phi ~ 1.3868`.
  So we expect the best chain to sit against `pi/2`, with a few coarse intervals rather
  than many fine ones.
  - Refining a fixed range uniformly makes the gain fall like `1/n^2`.
  - So the gain should saturate after small `n`. The optimiser can still shrink unneeded
    intervals, down to the gap-ratio bound e^-12, so the gain should not have to fall;
    any fall at large `n` would mean the optimiser failed to find that.
  - Our rough size estimate stays at a total gain `4|dJ|` of order 1e-5 to 1e-4.
