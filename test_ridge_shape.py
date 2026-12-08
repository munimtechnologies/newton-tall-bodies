# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Gate T0 of arm 17a (PREREG-ARM17A.md): ridge_shape.py against bodies and inequalities with known answers."""
import math
import unittest

import numpy as np

import gap_anatomy as ga
import ridge_shape as rs

PI = math.pi
K, NT = 1024, 200


class TestClosedForms(unittest.TestCase):
    def test_cone_and_ridge_values(self):
        self.assertAlmostEqual(rs.hull_J_exact(0.0), PI, places=12)
        self.assertAlmostEqual(rs.hull_J_exact(1.0), 2.5 * PI - 16.0 / 3.0, places=12)
        self.assertAlmostEqual(rs.hull_H_quad(0.0, n=20000), PI, delta=1e-6)

    def test_best_segment_is_stationary_and_matches_literature(self):
        a = rs.A_STAR
        self.assertAlmostEqual(-4.0 + 3.0 * PI * a - 4.0 * a * a, 0.0, places=12)
        self.assertAlmostEqual(a, 0.55527, delta=1e-5)             # Lokutsievskiy-Wachsmuth-Zelikin, arXiv:2009.12128
        self.assertAlmostEqual(rs.hull_J_exact(a), 2.145, delta=1e-3)
        for b in (a - 0.05, a + 0.05, 0.0, 1.0):
            self.assertGreater(rs.hull_J_exact(b), rs.hull_J_exact(a))

    def test_area_rate_integrates_to_pi(self):
        t = (np.arange(4000) + 0.5) / 4000
        for a in (0.0, 0.3, rs.A_STAR, 1.0):
            self.assertAlmostEqual(float(np.sum(rs.hull_w(a, t)) / 4000), PI, delta=1e-9)

    def test_ridge_hoelder_cost_is_near_1_48_and_above_the_floors(self):
        h = rs.hull_H_quad(1.0, n=20000)
        self.assertGreater(h, 1.47)
        self.assertLess(h, 1.50)
        self.assertGreater(h, rs.FLOOR_BOG)

    def test_hoelder_cost_below_cost_for_every_segment(self):
        for a in (0.2, rs.A_STAR, 0.8, 1.0):
            self.assertLess(rs.hull_H_quad(a, n=20000), rs.hull_J_exact(a))
            self.assertLessEqual(rs.hull_H_quad(a, n=20000) + rs.hull_lemma_quad(a, n=20000),
                                 rs.hull_J_exact(a) + 1e-6)


class TestLevelArrays(unittest.TestCase):
    def test_sums_agree_with_gap_anatomy(self):
        pts = ga.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5)])
        lv = rs.level_arrays(pts, 512, 50)
        ref = ga.level_sets(pts, 512, 50)
        ell, H, V = lv["ell"], lv["H"], lv["V"]
        self.assertLess(float(np.max(np.abs(ell.sum(axis=0) - ref["P"]))), 1e-9)
        self.assertLess(float(np.max(np.abs(0.5 * (H * ell).sum(axis=0) - ref["A"]))), 1e-9)
        self.assertLess(float(np.max(np.abs((V * ell).sum(axis=0) - ref["S1"]))), 1e-9)
        self.assertLess(float(np.max(np.abs((V ** 3 * ell).sum(axis=0) - ref["S3"]))), 1e-9)

    def test_speed_is_at_least_g_everywhere(self):
        pts = ga.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5), (0.9, 0.3, 0.2)])
        lv = rs.level_arrays(pts, 512, 100)
        G = (1.0 - lv["H"]) / lv["t"][None, :]
        self.assertGreaterEqual(float(np.min(lv["V"] - G)), -1e-9)
        self.assertGreaterEqual(float(np.min(lv["V"])), -1e-12)
        self.assertLessEqual(float(np.max(lv["H"])), 1.0 + 1e-12)


class TestWaterfill(unittest.TestCase):
    def test_no_floor_gives_hoelder(self):
        rng = np.random.default_rng(17)
        ell = rng.uniform(0.1, 1.0, size=(40, 6))
        w = rng.uniform(0.5, 3.0, size=6)
        val, lam = rs.waterfill(np.zeros((40, 6)), ell, w)
        P = ell.sum(axis=0)
        self.assertLess(float(np.max(np.abs(val - w ** 3 / P ** 2))), 1e-9)
        self.assertLess(float(np.max(np.abs(lam - w / P))), 1e-9)

    def test_tight_floor_gives_shape_charge(self):
        rng = np.random.default_rng(18)
        ell = rng.uniform(0.1, 1.0, size=(30, 5))
        G = rng.uniform(0.0, 2.0, size=(30, 5))
        w = (G * ell).sum(axis=0)
        val, _ = rs.waterfill(G, ell, w)
        self.assertLess(float(np.max(np.abs(val - (G ** 3 * ell).sum(axis=0)))), 1e-8)

    def test_never_above_feasible_speeds_and_never_below_both_bounds(self):
        rng = np.random.default_rng(19)
        for _ in range(20):
            ell = rng.uniform(0.05, 1.0, size=(25, 4))
            G = rng.uniform(0.0, 1.5, size=(25, 4))
            v = G + rng.uniform(0.0, 1.0, size=(25, 4)) * (rng.uniform(size=(25, 4)) < 0.5)
            w = (v * ell).sum(axis=0)
            val, lam = rs.waterfill(G, ell, w)
            P = ell.sum(axis=0)
            self.assertTrue(np.all(val <= (v ** 3 * ell).sum(axis=0) * (1 + 1e-9)))
            self.assertTrue(np.all(val >= w ** 3 / P ** 2 * (1 - 1e-9)))
            self.assertTrue(np.all(val >= (G ** 3 * ell).sum(axis=0) * (1 - 1e-9)))
            self.assertTrue(np.all(np.abs((np.maximum(G, lam[None, :]) * ell).sum(axis=0) - w) <= 1e-9 * (1 + w)))

    def test_against_sorted_brute_force(self):
        rng = np.random.default_rng(20)
        ell = rng.uniform(0.1, 1.0, size=12)
        G = rng.uniform(0.0, 1.0, size=12)
        w = float((G * ell).sum() + 0.7)
        best = None
        for lam in np.linspace(0.0, 3.0, 300001):
            f = float((np.maximum(G, lam) * ell).sum())
            if f >= w:
                best = float((np.maximum(G, lam) ** 3 * ell).sum())
                break
        val, _ = rs.waterfill(G[:, None], ell[:, None], np.array([w]))
        self.assertAlmostEqual(float(val[0]), best, delta=1e-3)


class TestKnownBodies(unittest.TestCase):
    def test_segment_hulls(self):
        for a in (0.0, 0.5, rs.A_STAR, 1.0):
            res, _ = rs.measure(rs.hull_points(a), K, NT, with_bog=False)
            self.assertAlmostEqual(res["J"], rs.hull_J_exact(a), delta=3e-3)
            self.assertAlmostEqual(res["H"], rs.hull_H_quad(a, n=20000), delta=3e-3)
            self.assertAlmostEqual(res["area_integral_w"], PI, delta=3e-3)
            self.assertAlmostEqual(res["SC"] / res["J"], 1.0, delta=1e-8)      # v = g on a hull body
            self.assertAlmostEqual(res["W"] / res["J"], 1.0, delta=1e-8)
            self.assertLess(abs(res["max_P_over_cpl"] - 1.0), 1e-6)            # coupling is an equality
            self.assertGreaterEqual(res["C_elementary"], rs.FLOOR_ELEM - 3e-3)
            if a > 0.0:
                self.assertAlmostEqual(res["lemma_2mV"], rs.hull_lemma_quad(a, n=20000), delta=3e-3)

    def test_offset_apex(self):
        a = 0.4
        res, _ = rs.measure(ga.apex_points(a), K, NT, with_bog=False)
        self.assertAlmostEqual(res["J"], PI * (1 + 1.5 * a * a), delta=3e-3)
        self.assertAlmostEqual(res["H"], PI, delta=3e-3)
        self.assertAlmostEqual(res["SC"] / res["J"], 1.0, delta=1e-8)
        self.assertAlmostEqual(res["capture_W"], 1.0, delta=1e-6)
        self.assertAlmostEqual(res["capture_lemma"], 2.0 / 3.0, delta=5e-3)

    def test_two_level_body_chain(self):
        pts = ga.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5)])
        res, bins = rs.measure(pts, K, NT, with_bog=False)
        ref, _ = ga.run_one(pts, K, NT, with_bog=False)
        self.assertAlmostEqual(res["J"], ref["J"], delta=1e-9)
        self.assertAlmostEqual(res["H"], ref["H"], delta=1e-9)
        self.assertAlmostEqual(res["lemma_2mV"], ref["lemma_2mV"], delta=1e-9)
        self.assertAlmostEqual(res["C_elementary"], ref["C_elementary"], delta=1e-9)
        self.assertLessEqual(res["W"], res["J"] * (1 + 1e-9))
        self.assertGreaterEqual(res["W"], res["H"] * (1 - 1e-9))
        self.assertGreaterEqual(res["W"], res["SC"] * (1 - 1e-9))
        self.assertGreaterEqual(res["min_v_minus_g"], -1e-9)
        self.assertLessEqual(res["max_W_minus_F_rel"], 1e-9)
        self.assertGreater(res["nonhull_boundary_fraction"], 0.0)              # the lower points bend h in t
        self.assertEqual(len(bins), 10)
        self.assertAlmostEqual(sum(b["J"] for b in bins), res["J"], delta=1e-9)

    def test_scan_body_runs(self):
        r, _ = ga.run_one(rs.scan_points(0.6, 0.5), 256, 100, with_bog=False)
        self.assertAlmostEqual(r["area_integral_w"], PI, delta=2e-2)
        self.assertGreaterEqual(r["J"], r["H"] - 1e-9)

    def test_height_must_be_one(self):
        with self.assertRaises(ValueError):
            rs.measure(np.array([[0.0, 0.0, 0.5]]), 64, 10, with_bog=False)


if __name__ == "__main__":
    unittest.main()
