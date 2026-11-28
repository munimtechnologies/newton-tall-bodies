# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""The straddle one order further, and its law at the threshold (ADDENDUM-THRESHOLD-2.md).

With delta = lambda d^2 (ADDENDUM-THRESHOLD-1.md, regime.py):

    dJ_s = K(lambda) d^3 + f4(lambda) d^4 + O(d^5),
    f4(lambda) = a (3a^2 - 1) lambda + 9a/4 + 3a^3/4 - 2a g(lambda).

Near the threshold, with eps = 1 - 3a^2 > 0 small, delta = t eps and d = s eps:

    dJ_s = eps^4 F(t, s) + O(eps^5),
    F(t, s) = a0 t (t - 1) s^2 + (14 t/9 - 2/3) s^3 + (5 a0 / 2) s^4 + 0.4 s^5 / t,

with a0 = 1/sqrt(3). F_star() returns (F*, t*, s*); by hand F* = -0.00404 at (0.254, 0.232).

Pure Python (math only), so it runs anywhere.
"""
from __future__ import annotations

import math

A_CRIT = 1.0 / math.sqrt(3.0)
Q_TAIL = 0.4                      # g(lambda) ~ 0.4 / lambda: the 0.4 d^5 / delta term


def g_lambda(lam):
    return (2 * lam / 5 + 1.0 / 7) / (lam + 0.5) ** 2


def f4_coef(lam, a):
    """d^4 coefficient of dJ_s at delta = lambda d^2."""
    return a * (3 * a * a - 1) * lam + 2.25 * a + 0.75 * a ** 3 - 2 * a * g_lambda(lam)


def f4_parts(lam, a):
    """The four pieces of f4 as they come out of the expansion (before simplification)."""
    mu = lam + 0.5
    I = lam ** 3 + lam ** 2 / 2 + 3 * lam / 20 + 1.0 / 56
    triangles = lam * (2 * a + a ** 3) + 17 * a / 24 - a ** 3 / 2
    cone_new = -2 * a * I / mu ** 2
    pi_term = a * (2 * a * a * mu - lam + 2.0 / 3)
    removed = -(a / 8 - a ** 3 / 4)
    return triangles, cone_new, pi_term, removed


def f4_large_lambda_const(a):
    return 2.25 * a + 0.75 * a ** 3


def c3_delta_slope(a):
    """d c3 / d delta at delta = 0, from c3 in PREREG-STRADDLE.md."""
    return 2 * a * a + 2.0 / 3 + 2 * a ** 4


def F_scaled(t, s, a0=A_CRIT):
    """Leading-order eps^-4 dJ_s at delta = t eps, d = s eps (a0 = 1/sqrt(3) for the law)."""
    return (a0 * t * (t - 1) * s * s
            + (c3_delta_slope(a0) * t - 2.0 / 3) * s ** 3
            + f4_large_lambda_const(a0) * s ** 4
            + Q_TAIL * s ** 5 / t)


def _golden(f, lo, hi, tol=1e-13, it=200):
    gr = (math.sqrt(5.0) - 1) / 2
    x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(it):
        if hi - lo < tol:
            break
        if f1 < f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - gr * (hi - lo)
            f1 = f(x1)
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + gr * (hi - lo)
            f2 = f(x2)
    x = 0.5 * (lo + hi)
    return x, f(x)


def _best_s(t, a0=A_CRIT):
    # for 0 < t < 1, F(t, .) has exactly one interior minimum on s > 0
    return _golden(lambda s: F_scaled(t, s, a0), 1e-4, 2.0)


def F_star(a0=A_CRIT):
    """(F*, t*, s*): minimum of F over 0 < t < 1, s > 0."""
    ts = [0.01 * k for k in range(2, 99)]
    vals = [(_best_s(t, a0)[1], t) for t in ts]
    _, t0 = min(vals)
    t_best, Fv = _golden(lambda t: _best_s(t, a0)[1], max(0.005, t0 - 0.02), min(0.995, t0 + 0.02))
    s_best = _best_s(t_best, a0)[0]
    return Fv, t_best, s_best


def law(a, Fstar=None):
    """Leading-order best dJ_s for a just below 1/sqrt(3): F* (1 - 3a^2)^4 (None if a >= A_CRIT)."""
    eps = 1 - 3 * a * a
    if eps <= 0:
        return None
    if Fstar is None:
        Fstar = F_star()[0]
    return Fstar * eps ** 4


if __name__ == "__main__":
    Fv, t, s = F_star()
    print(f"F* = {Fv:.8e} at t* = {t:.6f}, s* = {s:.6f}; lambda_at_best*eps = {t / s ** 2:.4f}")
