# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""The straddle (straddle.py, PREREG-STRADDLE.md) in the regime delta = lambda d^2.

ADDENDUM-THRESHOLD-1.md derives by hand: with delta = 1 - y = lambda d^2 and lambda fixed,

    dJ_s = K(lambda) d^3 + O(d^4),
    K(lambda) = 2 a^2 - 2/3 + g(lambda),   g(lambda) = (2 lambda / 5 + 1/7) / (lambda + 1/2)^2.

Equivalent unsimplified form, as it comes out of the expansion term by term:

    K(lambda) = 2 a^2 - 1/6 - lambda + I(lambda) / (lambda + 1/2)^2,
    I(lambda) = int_0^1 (lambda + u^2/2)^3 du = lambda^3 + lambda^2/2 + 3 lambda/20 + 1/56.

Consistency with what was already on record (PREREG-STRADDLE.md):
  * lambda -> inf: K -> 2 a^2 - 2/3 = (2/3)(3 a^2 - 1), the delta -> 0 limit of c3, and the
    leading correction 0.4 / lambda is the 0.4 y^2 d^5 / delta cone term;
  * K'(0) = -24/35 = -0.685714..., the "-0.6857 d" delta-derivative recorded there.

g > 0 for every lambda >= 0, so K(lambda) > (2/3)(3 a^2 - 1): for a >= 1/sqrt(3) the straddle
has a positive leading term in this regime too.
"""
from __future__ import annotations

import math

A_CRIT = 1.0 / math.sqrt(3.0)


def I_lambda(lam):
    return lam ** 3 + lam ** 2 / 2 + 3 * lam / 20 + 1.0 / 56


def g_lambda(lam):
    return (2 * lam / 5 + 1.0 / 7) / (lam + 0.5) ** 2


def K_coef(lam, a):
    """Float K(lambda) for ridge half-length a."""
    return 2 * a * a - 2.0 / 3 + g_lambda(lam)


def K_coef_unsimplified(lam, a):
    return 2 * a * a - 1.0 / 6 - lam + I_lambda(lam) / (lam + 0.5) ** 2


def K_coef_mp(lam, a):
    """K(lambda) in mpmath at the current precision (lam, a given as exact binary floats)."""
    import mpmath
    L = mpmath.mpf(lam)
    A = mpmath.mpf(repr(a))
    return 2 * A * A - mpmath.mpf(2) / 3 + (2 * L / 5 + mpmath.mpf(1) / 7) / (L + mpmath.mpf(1) / 2) ** 2


def lambda_star(a):
    """For 3a^2 < 1: the lambda above which K(lambda) < 0 (largest root of
    k (l + 1/2)^2 = 2 l/5 + 1/7 with k = 2/3 - 2 a^2). None if 3a^2 >= 1."""
    k = 2.0 / 3 - 2 * a * a
    if k <= 0:
        return None
    # k l^2 + (k - 2/5) l + (k/4 - 1/7) = 0
    A, B, C = k, k - 0.4, k / 4 - 1.0 / 7
    disc = B * B - 4 * A * C
    return (-B + math.sqrt(disc)) / (2 * A)
