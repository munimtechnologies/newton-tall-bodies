# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Unit tests for regime4.py (ADDENDUM-THRESHOLD-2.md). Run: python -m unittest -v test_regime4"""
from __future__ import annotations

import math
import unittest

import regime as rg
import regime4 as r4
import straddle as st

LAMS = [0.0, 0.0625, 0.25, 1.0, 3.0, 10.0]
AS = [0.3, 0.5, 0.5300674211893, r4.A_CRIT, 0.6]


class TestF4Algebra(unittest.TestCase):
    def test_parts_sum_to_simplified(self):
        for a in AS:
            for lam in LAMS:
                self.assertAlmostEqual(sum(r4.f4_parts(lam, a)), r4.f4_coef(lam, a), places=12)

    def test_linear_lambda_term_is_c2_delta_slope(self):
        # a(3a^2-1) lambda d^4 = a(3a^2-1) delta d^2: the linear-in-delta part of c2
        h = 1e-7
        for a in AS:
            slope_c2 = st.c2_coef(1.0 - h, a=a) / h
            lam1, lam2 = 50.0, 60.0
            lin = ((r4.f4_coef(lam2, a) + 2 * a * r4.g_lambda(lam2))
                   - (r4.f4_coef(lam1, a) + 2 * a * r4.g_lambda(lam1))) / (lam2 - lam1)
            self.assertAlmostEqual(lin, a * (3 * a * a - 1), places=10)
            self.assertAlmostEqual(lin, slope_c2, delta=1e-5)

    def test_parity_and_a_zero(self):
        for a in AS:
            for lam in LAMS:
                self.assertAlmostEqual(r4.f4_coef(lam, -a), -r4.f4_coef(lam, a), places=12)
        for lam in LAMS:
            self.assertEqual(r4.f4_coef(lam, 0.0), 0.0)

    def test_c3_delta_slope_matches_c3(self):
        h = 1e-7
        for a in AS:
            num = (st.c3_coef(1.0 - h, a=a) - st.c3_coef(1.0, a=a)) / h
            self.assertAlmostEqual(num, r4.c3_delta_slope(a), delta=1e-5)

    def test_F_star(self):
        Fv, t, s = r4.F_star()
        self.assertTrue(-0.00410 < Fv < -0.00398, Fv)
        self.assertTrue(0.235 < t < 0.275, t)
        self.assertTrue(0.215 < s < 0.250, s)
        # it is a minimum: nearby points are higher
        for dt, ds in ((0.01, 0), (-0.01, 0), (0, 0.01), (0, -0.01)):
            self.assertGreater(r4.F_scaled(t + dt, s + ds), Fv)


class TestAgainstClosedForm(unittest.TestCase):
    """Direct 80-digit values of the exact closed form (straddle.mp_value)."""

    def _ratio(self, d, lam, a):
        import mpmath
        v = st.mp_value(d, lam * d * d, a=a, dps=80)
        mpmath.mp.dps = 80
        K = rg.K_coef_mp(lam, a)
        return (mpmath.mpf(v) / mpmath.mpf(d) ** 3 - K) / mpmath.mpf(d)

    def test_f4_richardson(self):
        for a, lam in ((0.55, 1.0), (r4.A_CRIT, 3.0), (0.5, 0.25)):
            r1 = self._ratio(2.0 ** -12, lam, a)
            r2 = self._ratio(2.0 ** -11, lam, a)
            est = float(2 * r1 - r2)
            pred = r4.f4_coef(lam, a)
            self.assertLessEqual(abs(est - pred), 1e-3 * abs(pred) + 1e-4, (a, lam, est, pred))

    def test_threshold_law_at_optimum(self):
        import mpmath
        a = r4.A_CRIT - 0.0005
        mpmath.mp.dps = 80
        A = mpmath.mpf(repr(a))
        eps = float(1 - 3 * A * A)
        Fv, t, s = r4.F_star()
        d, delta = s * eps, t * eps
        v = float(st.mp_value(d, delta, a=a, dps=80))
        ratio = v / (Fv * eps ** 4)
        self.assertTrue(0.95 <= ratio <= 1.05, ratio)


if __name__ == "__main__":
    unittest.main()
