# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for lower_bound.py (LOWER-BOUND.md, gate L0)."""
import math
import unittest
from fractions import Fraction

import lower_bound as lb


class TestLowerBound(unittest.TestCase):
    def test_elementary_closed_form(self):
        el = lb.elementary()
        f = lb.elementary_float()
        self.assertAlmostEqual(f, 0.92450, delta=2e-5)
        self.assertLessEqual(el["bound_lo"], Fraction(f) + Fraction(1, 10 ** 9))
        self.assertGreaterEqual(el["bound_hi"], Fraction(f) - Fraction(1, 10 ** 9))
        self.assertLess(el["bound_hi"] - el["bound_lo"], Fraction(1, 10 ** 20))
        self.assertGreater(el["bound_lo"], Fraction(math.pi / 4))

    def test_elementary_matches_riemann_sum_of_Q(self):
        self.assertAlmostEqual(lb.generic_lower_sum(lb.Q, 200000), lb.elementary_float(), delta=1e-4)

    def test_radial_profile_gives_27pi_over_32(self):
        # With P(a) = 2 sqrt(pi a) (disks) the chain is an equality for the radial optimum.
        v = lb.generic_lower_sum(lambda a: 2 * math.sqrt(math.pi * a), 200000)
        exact = 27 * math.pi / 32
        self.assertLessEqual(v, exact)
        self.assertGreater(v, exact - 0.02)

    def test_families_chain(self):
        a, P = lb.family_float(3, 0.0)
        self.assertAlmostEqual(a, 0.0, delta=1e-15)
        self.assertAlmostEqual(P, 4.0, delta=1e-15)
        for m in range(3, 60):
            a_end, P_end = lb.family_float(m, 2 * math.pi / m)
            a_next, P_next = lb.family_float(m + 1, 0.0)
            self.assertAlmostEqual(a_end, lb.regular_area(m), delta=1e-12)
            self.assertAlmostEqual(a_end, a_next, delta=1e-12)
            self.assertAlmostEqual(P_end, P_next, delta=1e-12)
            self.assertAlmostEqual(P_end, 2 * m * math.sin(math.pi / m), delta=1e-12)

    def test_family_monotone_in_t(self):
        for m in (3, 4, 5, 8, 30):
            prev = None
            for k in range(0, 1001):
                t = 2 * math.pi / m * k / 1000
                a, P = lb.family_float(m, t)
                if prev is not None:
                    self.assertGreaterEqual(a, prev[0] - 1e-15)
                    self.assertGreaterEqual(P, prev[1] - 1e-15)
                prev = (a, P)

    def test_pmax_between_band_and_Q(self):
        prev = 0.0
        for i in range(1, 2000):
            a = math.pi * i / 2000
            p = lb.pmax(a)
            self.assertGreaterEqual(p + 1e-12, lb.band_perimeter(a))
            self.assertLessEqual(p, lb.Q(a) + 1e-12)
            self.assertLessEqual(p, 2 * math.pi + 1e-12)
            self.assertGreaterEqual(p, prev - 1e-12)
            prev = p

    def test_pmax_small_area_expansion(self):
        for a in (1e-3, 1e-2):
            self.assertAlmostEqual(lb.pmax(a), 4 + a, delta=a * a)

    def test_random_convex_polygons_respect_bounds(self):
        rc = lb.random_checks(3000, seed=7)
        self.assertLessEqual(rc["max_P_minus_Pmax"], 1e-9)
        self.assertLessEqual(rc["max_P_minus_Q"], 1e-9)

    def test_rigorous_sums_bracket(self):
        coarse = lb.bogosel_bound(M=20, n3=200, n_mid=20, n_far=10, m_mid=8)
        fine = lb.bogosel_bound(M=40, n3=800, n_mid=40, n_far=10, m_mid=10)
        self.assertLessEqual(coarse["S_lo"], fine["S_hi"])
        self.assertLessEqual(fine["S_lo"], coarse["S_hi"])
        self.assertLess(fine["S_lo"], fine["S_hi"])
        self.assertLess(fine["S_hi"] - fine["S_lo"], Fraction(3, 100))
        # Pmax <= Q pointwise, so the Bogosel bound can only be larger than the elementary one
        self.assertGreater(fine["bound_lo"], lb.elementary()["bound_lo"])
        # a lower bound must not exceed any known body: our best (2.1398...) and the radial optimum
        self.assertLess(fine["bound_hi"], Fraction(2139803452352976, 10 ** 15))
        self.assertLess(fine["bound_hi"], Fraction(27 * math.pi / 32))
        # the float lower sum of Pmax agrees with the rigorous bracket
        f = lb.generic_lower_sum(lb.pmax, 20000)
        self.assertLessEqual(float(fine["bound_lo"]) - 1e-3, f)
        self.assertLessEqual(f, float(fine["bound_hi"]) + 1e-9)

    def test_endpoint_helpers_never_order_intervals(self):
        lb.iv.dps = 30
        x = lb.iv.mpf([-1, 2])
        self.assertEqual(lb.lo_frac(x), -1)
        self.assertEqual(lb.hi_frac(x), 2)
        self.assertEqual(lb.round_down(Fraction(19, 10), 0 + 1), "1.9")
        self.assertEqual(lb.round_down(Fraction(1999, 1000), 2), "1.99")
        self.assertEqual(lb.round_up(Fraction(1991, 1000), 2), "2.00")


if __name__ == "__main__":
    unittest.main()
