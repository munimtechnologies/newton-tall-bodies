# Note: a second, term-by-term derivation of the straddle expansion (arm 4)

Written 2026-11-27 (about 19:20Z), before any output of any arm existed. newton-straddle-v1
and arms 1-3 are still waiting for compute. Made with AI agents working in the name of MV2
(Munim, Inc.). No human expert has checked it yet. Text CC BY 4.0.

PREREG-STRADDLE.md states the hand expansion that criterion S1 tests:

    dJ_s = c2 d^2 + c3 d^3 + O(d^4)      (delta = 1 - y fixed, d -> 0)
    c2 = a delta (3a^2/y - 1)
    c3 = 2a^2 y + 4a^2 delta - 2y/3 + 2a^4 delta + 6a^4 delta^2/y + 4a^4 delta^3/y^2

This note derives the expansion again from scratch, one term of the exact formula at a time,
so that S1 tests two independent derivations instead of one. The exact formula is

    dJ_s = A + C - B + Pi - a,
    A  = 2A1 (1 - a sin d)^2,           2A1 = y sin d + a delta - a(1 - cos d)
    B  = 2 C(P0; pi/2-d, pi/2) = int_0^d (1 - a sin u)^3 du
    C  = C(P; pi/2-d, pi/2+d)  = (1/(2h^2)) int_{-d}^{d} (1 - y cos v)^3 dv
    Pi = a y^3 / (1-h)^2,                h = (1 - y cos d)/(1 - a sin d).

First, the pieces themselves were checked again:

* `2A1` is twice the area of the projected triangle `(a,0), (sin d, cos d), (0,y)`.
* `(1 - a sin d)^2` is `|grad|^-2` on the tangent plane `(1 - X.b)/(1 - P0.b)`.
* The cone term is the area element `(1/2)(1 - p.b) dt` times `(1 - p.b)^2/h^2`.
* `Pi` is the area `a y` times `|grad|^-2 = (y/(1-h))^2`.

## Ingredients (s = sin d, k = cos d)

    s = d - d^3/6,   1 - k = d^2/2 + O(d^4)
    1/(1 - a s) = 1 + a d + a^2 d^2 + (a^3 - a/6) d^3 + O(d^4)
    h = delta + a delta d + (a^2 delta + y/2) d^2 + (a^3 delta - a delta/6 + a y/2) d^3 + O(d^4)

## Term by term

**A.** `2A1 = a delta + y d - (a/2) d^2 - (y/6) d^3` and
`(1 - a s)^2 = 1 - 2a d + a^2 d^2 + (a/3) d^3`, so

    A = a delta + (y - 2a^2 delta) d + (-a/2 - 2a y + a^3 delta) d^2
        + (a^2 delta/3 + a^2 y + a^2 - y/6) d^3.

**B.** `(1 - a sin u)^3 = 1 - 3a u + 3a^2 u^2 + O(u^3)`, so

    B = d - (3a/2) d^2 + a^2 d^3.

**C.** `(1 - y cos v)^3 = delta^3 + (3/2) delta^2 y v^2 + O(v^4)` integrates to
`2 delta^3 d + delta^2 y d^3`. With `h = delta(1 + eta)`, `eta = a d + (a^2 + y/(2 delta)) d^2`,
we get `(1 + eta)^-2 = 1 - 2a d + (a^2 - y/delta) d^2`, so

    C = delta d - 2a delta d^2 + (a^2 delta - y/2) d^3.

**Pi.** `1 - h = y (1 - e)` with `e = e1 d + e2 d^2 + e3 d^3`:

* `e1 = a delta/y`;
* `e2 = a^2 delta/y + 1/2`;
* `e3 = (a^3 delta - a delta/6 + a y/2)/y`.

Then `(1 - e)^-2 = 1 + 2e + 3e^2 + 4e^3`, and

    Pi = a y + 2a^2 delta d + (2a^3 delta + a y + 3a^3 delta^2/y) d^2
         + (2a^4 delta + (8/3) a^2 delta + a^2 y + 6a^4 delta^2/y + 4a^4 delta^3/y^2) d^3.

## Sum

* `d^0`: `a delta + a y - a = 0`.
* `d^1`: `(y - 2a^2 delta) + delta + 2a^2 delta - 1 = 0`.
* `d^2`: `a(3/2 - 1/2) - a y - 2a delta + 3a^3 delta + 3a^3 delta^2/y = -a delta + 3a^3 delta/y`,
  which is `a delta (3a^2/y - 1)` = **c2**.
* `d^3`: `(1/3 + 8/3 + 1) a^2 delta + 2a^2 y - (1/6 + 1/2) y + 2a^4 delta + 6a^4 delta^2/y
  + 4a^4 delta^3/y^2`, which is **c3** exactly.

So the second derivation agrees with the pre-registered `c2` and `c3`, term for term.

## What this does and does not settle

* The second-order term is negative whenever `3a^2 < y < 1`. For the LZ apex,
  `3a^2 = 0.84292`, which is below `1` by a wide margin (`a < 1/sqrt 3 = 0.57735`).
* So, if the geometric claim of PREREG-STRADDLE.md holds (the four pieces are the upper
  surface of `conv(LZ U {P})`), then for every fixed `y` in `(0.843, 1)` and every small
  enough `d`, the straddle body has strictly smaller `J_inf` than the LZ body. This statement
  needs no numerics beyond the sign of `3a^2/y - 1`.
* "Second order" here means second order in the angular width `d`, at fixed `delta`. The
  height change of the body is about `a delta d`, so the gain is also quadratic in the size of
  the perturbation. LWZ's Theorem 6 gains at third order inside a conical part. The two are
  different parametrisations, so the orders compare only loosely.
* The note does not check the geometric claim (that is S3's job, on a test body with the same
  local structure), and it does not bound the `O(d^4)` remainder (that is S2's job, in
  interval arithmetic).
* Two derivations by AI agents are not an expert check. The job's S1 fit is the real test.

## Size of the gain, from the expansion only (not a prediction update)

Near `delta -> 0`, `c3 = (2/3)(3a^2 - 1) + 1.39 delta + O(delta^2) = -0.1047 + 1.39 delta`.
So `c3` changes sign near `delta = 0.075`, and for larger `delta` only the `d^2` term gains.
The arm-3 cone term (`~0.4 y^2 d^5/delta`) limits `d`. Spot values of
`c2 d^2 + c3 d^3 + 0.4 y^2 d^5/delta`:

| delta | d    | estimate of dJ_s |
|-------|------|------------------|
| 0.05  | 0.05 | -9.4e-6          |
| 0.02  | 0.05 | -7.3e-6          |
| 0.05  | 0.10 | +0.8e-5          |

The best of these three spot values gives `2 dJ_s` of about `-1.9e-5`. These are spot values,
not an optimisation, and the `d^4` terms are missing. The value is inside the pre-registered
range `[-1e-4, -6e-6]`, a little smaller in size than its central value of `-2.5e-5`. The
pre-registered predictions are not changed; this table is recorded only so that it can be
compared with the job's output afterwards.
