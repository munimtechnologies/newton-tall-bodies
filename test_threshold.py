# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for job_threshold.py (arm 5, PREREG-THRESHOLD.md)."""
import math
import unittest

import numpy as np

import straddle as st
import job_threshold as jt


class TestThreshold(unittest.TestCase):
    def test_c2_sign_switch(self):
        ys = np.linspace(0.2, 0.999, 2000)
        for a in (0.45, 0.50, 0.53, 0.56, 0.57):
            self.assertTrue(any(st.c2_coef(y, a=a) < 0 for y in ys), a)
        for a in (jt.A_CRIT + 1e-9, 0.585, 0.60, 0.65):
            self.assertTrue(all(st.c2_coef(y, a=a) >= 0 for y in ys), a)

    def test_c3_limit_is_arm3_coefficient(self):
        for a in (0.5, jt.A_CRIT, 0.6):
            self.assertAlmostEqual(st.c3_coef(1.0 - 1e-12, a=a), (2.0 / 3.0) * (3 * a * a - 1), places=9)

    def test_float_matches_mp(self):
        import mpmath
        for a, d, dl in ((0.60, 0.01, 0.05), (0.50, 0.1, 0.2), (jt.A_CRIT, 0.003, 0.002)):
            v = st.straddle_float(d, dl, a)
            mpmath.mp.dps = 50
            w = float(st.mp_value(d, dl, a=a))
            self.assertLessEqual(abs(v - w), 1e-14 + 1e-9 * abs(w), (a, d, dl, v, w))

    def test_small_d_expansion(self):
        import mpmath
        for a in (0.50, 0.60):
            y, d = 0.95, 1e-3
            mpmath.mp.dps = 50
            v = float(st.mp_value(d, 1.0 - y, a=a))
            pred = st.c2_coef(y, a=a) * d * d + st.c3_coef(y, a=a) * d ** 3
            self.assertLessEqual(abs(v - pred), 1e-9, (a, v, pred))

    def test_interval_point_apex_contains_value(self):
        import mpmath
        a, d, dl = 0.55, 0.05, 0.03
        enc = st.interval_straddle(d, dl, a_lo=a, a_hi=a)
        self.assertTrue(enc["checks"]["ok"])
        mpmath.mp.dps = 50
        a_bin = mpmath.mpf(a)
        r = st.straddle_generic(mpmath.mpf(d), mpmath.mpf(dl), a_bin, mpmath)
        self.assertTrue(mpmath.mpf(enc["dJ_lower"]) - mpmath.mpf("1e-24") <= r["dJ"]
                        <= mpmath.mpf(enc["dJ_upper"]) + mpmath.mpf("1e-24"))

    def test_valid_mask_matches_validity_float(self):
        rng = np.random.default_rng(1)
        for _ in range(200):
            a = rng.uniform(0.45, 0.65)
            d = rng.uniform(0.002, st.D_MAX)
            dl = rng.uniform(1e-5, 0.6)
            m = bool(jt.valid_mask(np.array(d), np.array(dl), a))
            if m:
                self.assertTrue(st.validity_float(d, dl, a)["ok"], (a, d, dl))

    def test_scan_returns_valid_point(self):
        for a in (0.50, 0.62):
            d, dl, v, neg = jt.scan(a)
            self.assertTrue(math.isfinite(v))
            self.assertTrue(bool(jt.valid_mask(np.array(d), np.array(dl), a)))
            self.assertTrue(0.0 <= neg <= 1.0)


if __name__ == "__main__":
    unittest.main()
