# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for regime.py (ADDENDUM-THRESHOLD-1.md). Kept separate from test_threshold.py so
that arm 5's T0 is exactly the test set pre-registered in PREREG-THRESHOLD.md."""
import math
import unittest

import straddle as st
import regime as rg


class TestRegime(unittest.TestCase):
    def test_two_forms_agree(self):
        for a in (0.45, 0.53, rg.A_CRIT, 0.62):
            for lam in (0.0, 0.01, 0.3, 1.0, 3.0, 17.0, 400.0):
                self.assertAlmostEqual(rg.K_coef(lam, a), rg.K_coef_unsimplified(lam, a), places=9)

    def test_large_lambda_limit_is_c3_limit(self):
        for a in (0.5, rg.A_CRIT, 0.6):
            lam = 1e7
            self.assertAlmostEqual(rg.K_coef(lam, a), st.c3_coef(1.0 - 1e-12, a=a), places=6)
            # leading correction 0.4 / lambda (the 0.4 y^2 d^5 / delta cone term)
            self.assertAlmostEqual(rg.g_lambda(lam) * lam, 0.4, places=6)

    def test_slope_at_zero(self):
        h = 1e-7
        slope = (rg.K_coef(h, 0.53) - rg.K_coef(0.0, 0.53)) / h
        self.assertAlmostEqual(slope, -24.0 / 35.0, places=5)

    def test_value_at_zero(self):
        for a in (0.5, 0.6):
            self.assertAlmostEqual(rg.K_coef(0.0, a), 2 * a * a - 2.0 / 21, places=12)

    def test_g_positive_and_decreasing(self):
        prev = None
        for k in range(2001):
            lam = 0.01 * k
            g = rg.g_lambda(lam)
            self.assertGreater(g, 0.0)
            if prev is not None:
                self.assertLess(g, prev)
            prev = g

    def test_lambda_star(self):
        a = 0.5300674211893
        ls = rg.lambda_star(a)
        self.assertIsNotNone(ls)
        self.assertAlmostEqual(rg.K_coef(ls, a), 0.0, places=10)
        self.assertLess(rg.K_coef(ls * 1.01, a), 0.0)
        self.assertGreater(rg.K_coef(ls * 0.99, a), 0.0)
        self.assertIsNone(rg.lambda_star(rg.A_CRIT + 1e-9))

    def test_direct_value_small_d(self):
        import mpmath
        for a, lam in ((0.60, 1.0), (0.50, 4.0), (0.5300674211893, 0.25)):
            d = 2.0 ** -12
            delta = lam * d * d
            v = float(st.mp_value(d, delta, a=a, dps=80))
            pred = rg.K_coef(lam, a) * d ** 3
            # leaving out the g term would change pred by 5-60 %; d^4 terms are ~1e-14 here
            self.assertLessEqual(abs(v - pred), 0.02 * abs(pred) + 1e-14, (a, lam, v, pred))
        mpmath.mp.dps = 15


if __name__ == "__main__":
    unittest.main()
