# Copyright 2026 MV2, Munim, Inc.  Apache-2.0.
# Written by AI agents working in MV2's name.
"""Unit tests for anatomy18.py (gate T0).  Small grids; exact analytic controls."""
import math
import unittest

import numpy as np

import anatomy18 as A

PI = math.pi
K, NT = 1024, 400


class ClosedForms(unittest.TestCase):
    def test_ridge_values(self):
        self.assertAlmostEqual(A.hull_J(1.0), 2.5 * PI - 16.0 / 3.0, places=12)
        self.assertAlmostEqual(A.hull_T1(1.0), 5 * PI / 8 - 4.0 / 3.0, places=12)
        self.assertAlmostEqual(A.hull_T2(1.0), 15 * PI / 8 - 4.0, places=12)

    def test_hull_split_sums(self):
        for l in (0.0, 0.3, 0.514190, 0.7, 1.0):
            self.assertAlmostEqual(A.hull_T1(l) + A.hull_T2(l), A.hull_J(l), places=12)
            self.assertAlmostEqual(4 * A.hull_T1(l) + A.hull_top(l), A.hull_J(l), places=12)
            self.assertAlmostEqual(0.5 * (A.I1(l) + 4 * l), A.hull_J(l), places=12)

    def test_cone_and_apex(self):
        self.assertAlmostEqual(A.hull_J(0.0), PI, places=12)
        self.assertAlmostEqual(A.I1(0.0), 2 * PI, places=12)
        for a in (0.0, 0.4):
            self.assertAlmostEqual(A.apex_T1(a) + A.apex_T2(a), A.apex_J(a), places=12)

    def test_l_hull_is_stationary(self):
        lh = A.l_hull()
        self.assertAlmostEqual(-4 + 3 * PI * lh - 4 * lh * lh, 0.0, places=12)
        self.assertLess(abs(lh - 0.555271), 1e-5)

    def test_l_star(self):
        ls = A.l_star()
        self.assertAlmostEqual(4 * ls - A.I1(ls), 0.0, places=12)
        self.assertLess(abs(ls - 0.5365), 2e-4)
        self.assertLess(ls, A.l_hull())

    def test_warp_M_power_mean(self):
        for l in (0.3, 0.45, 0.5):
            x, y = 4 * l, A.I1(l)
            self.assertLess(x, y)
            # exact mean of u^{1/3} over [x, y] by fine quadrature
            u = np.linspace(x, y, 200001)
            mean = float(np.trapezoid(u ** (1.0 / 3.0), u) / (y - x))
            self.assertAlmostEqual(A.warp_M(l), mean, places=9)
            self.assertLess(A.warp_M(l) ** 3, A.hull_J(l))          # Jensen, strict
        ls = A.l_star()
        self.assertAlmostEqual(A.warp_M(ls) ** 3, A.hull_J(ls), places=9)
        self.assertEqual(A.warp_Jstar(0.7), A.hull_J(0.7))

    def test_warp_s_endpoints_and_convexity(self):
        t = np.linspace(0.0, 1.0, 1001)
        s, sp = A.warp_s(0.45, t)
        self.assertAlmostEqual(float(s[0]), 0.0, places=12)
        self.assertAlmostEqual(float(s[-1]), 1.0, places=12)
        self.assertTrue(np.all(np.diff(sp) > 0))                     # strictly convex warp
        self.assertTrue(np.allclose(np.gradient(s, t)[5:-5], sp[5:-5], rtol=1e-4, atol=1e-6))
        # J[s] = int s'^3 g(s) dt equals M^3 for the optimal warp
        g = A.I1(0.45) + (4 * 0.45 - A.I1(0.45)) * s
        J = float(np.trapezoid(sp ** 3 * g, t))
        self.assertAlmostEqual(J, A.warp_M(0.45) ** 3, places=4)


class Geometry(unittest.TestCase):
    def test_images_d2_counts(self):
        pts = A.images_d2([[0.5, 0.0, 1.0]])
        self.assertEqual(pts.shape, (2, 3))
        pts = A.images_d2([[0.5, 0.3, 0.5]])
        self.assertEqual(pts.shape, (4, 3))
        pts = A.images_d2([[0.0, 0.0, 1.0]])
        self.assertEqual(pts.shape, (1, 3))
        pts = A.images_d2([[0.5, 0.0, 1.0], [0.4, 0.2, 0.9], [0.6, 0.0, 0.8]])
        self.assertEqual(pts.shape, (8, 3))

    def test_upper_hull(self):
        hz, hs = A.upper_hull(np.array([0.0, 1.0]), np.array([1.0, 0.0]))
        self.assertEqual(list(hz), [0.0, 1.0])
        hz, hs = A.upper_hull(np.array([0.0, 0.5, 1.0]), np.array([1.0, 0.4, 0.0]))
        self.assertEqual(list(hz), [0.0, 1.0])                      # 0.4 < chord 0.5: dropped
        hz, hs = A.upper_hull(np.array([0.0, 0.5, 1.0]), np.array([1.0, 0.6, 0.0]))
        self.assertEqual(list(hz), [0.0, 0.5, 1.0])                 # 0.6 > chord: kept
        hz, hs = A.upper_hull(np.array([0.0, 0.5, 1.0]), np.array([1.0, 0.5, 0.0]))
        self.assertEqual(list(hz), [0.0, 1.0])                      # on the chord: dropped

    def test_cone_support_exact(self):
        body = A.cone_body()
        t = np.array([0.25, 0.5, 0.75])
        H, V, v0, v1, hT, x1 = body.support(np.array([0.0, 1.0, 2.0]), t)
        self.assertTrue(np.allclose(H, 1.0 - t[None, :]))
        self.assertTrue(np.allclose(V, 1.0))
        self.assertTrue(np.allclose(hT, 0.0) and np.allclose(x1, 0.0))

    def test_segment_hull_support_exact(self):
        l = 0.5
        body = A.segment_hull_body(l)
        th = np.array([0.0, PI / 3, PI / 2, PI])
        t = np.array([0.2, 0.9])
        H, V, v0, v1, hT, x1 = body.support(th, t)
        Vth = 1 - l * np.abs(np.cos(th))
        self.assertTrue(np.allclose(H, 1.0 - t[None, :] * Vth[:, None]))
        self.assertTrue(np.allclose(V, Vth[:, None]))
        self.assertTrue(np.allclose(hT, l * np.abs(np.cos(th))))
        self.assertTrue(np.allclose(x1, l * l))


class Controls(unittest.TestCase):
    def test_cone(self):
        r = A.analyze(A.cone_body(), K, NT)
        self.assertAlmostEqual(r["J"], PI, delta=1e-2)
        self.assertAlmostEqual(r["T1"], PI, delta=1e-2)
        self.assertAlmostEqual(r["AC"], 0.0, delta=1e-2)
        self.assertAlmostEqual(r["w_int"], PI, delta=1e-2)
        self.assertAlmostEqual(r["JF"], 27 * PI / 32, delta=1e-2)

    def test_apex(self):
        a = 0.4
        r = A.analyze(A.apex_body(a), K, NT)
        self.assertAlmostEqual(r["J"], A.apex_J(a), delta=1e-2)
        self.assertAlmostEqual(r["T1"], A.apex_T1(a), delta=1e-2)
        self.assertAlmostEqual(r["T2"], A.apex_T2(a), delta=1e-2)
        self.assertAlmostEqual(r["AC"], 0.0, delta=1e-2)
        self.assertTrue(math.isnan(r["JF"]))                          # h_T < 0 somewhere

    def test_segment_hulls(self):
        for l in (0.5, 1.0):
            r = A.analyze(A.segment_hull_body(l), K, NT)
            self.assertAlmostEqual(r["J"], A.hull_J(l), delta=2e-2)
            self.assertAlmostEqual(r["T1"], A.hull_T1(l), delta=2e-2)
            self.assertAlmostEqual(r["T2"], A.hull_T2(l), delta=2e-2)
            self.assertAlmostEqual(r["top"], A.hull_top(l), delta=2e-2)
            self.assertAlmostEqual(r["AC"], 0.0, delta=2e-2)
            self.assertGreaterEqual(r["min_ell"], -1e-9)
            self.assertAlmostEqual(r["acc_at"]["pi2"], 1.0, delta=1e-9)

    def test_warp_matches_lemma_w(self):
        l = 0.45
        r = A.analyze(A.WarpBody(l, lambda tt: A.warp_s(l, tt)), K, NT)
        self.assertAlmostEqual(r["J"], A.warp_M(l) ** 3, delta=2e-2)
        self.assertLess(r["J"], A.hull_J(l))
        self.assertGreater(r["AC"], 0.0)
        self.assertGreater(r["acc_at"]["pi2"], 1.0)
        rh = A.analyze(A.WarpBody(l, A.hull_warp), K, NT)
        self.assertAlmostEqual(rh["J"], A.hull_J(l), delta=2e-2)
        self.assertAlmostEqual(rh["AC"], 0.0, delta=2e-2)

    def test_sectors_sum_to_J(self):
        r = A.analyze(A.segment_hull_body(0.5), K, NT)
        self.assertAlmostEqual(sum(r["sectors_J"]), r["J"], places=9)


if __name__ == "__main__":
    unittest.main()
