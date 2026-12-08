# Tests for split_identity.py (arm 17s). MV2 of Munim, Inc. Apache-2.0.
# Exact analytic controls only; written before the code was ever run.
import math
import unittest

import numpy as np

import split_identity as si


class TestSplitIdentity(unittest.TestCase):
    def test_spectral_derivative(self):
        th = si.theta_grid(256)
        f = np.cos(3 * th) + 0.5 * np.sin(5 * th)
        self.assertLess(np.max(np.abs(si.d_theta(f, 1) - (-3 * np.sin(3 * th) + 2.5 * np.cos(5 * th)))), 1e-10)
        self.assertLess(np.max(np.abs(si.d_theta(f, 2) - (-9 * np.cos(3 * th) - 12.5 * np.sin(5 * th)))), 1e-9)

    def test_ellipse_support_disk(self):
        th = si.theta_grid(64)
        h = si.ellipse_support(th, c=(0.2, -0.1), p=0.3, q=0.3)
        self.assertLess(np.max(np.abs(h - (0.2 * np.cos(th) - 0.1 * np.sin(th) + 0.3))), 1e-14)

    def test_cone(self):
        b = si.Body("cone", [([0.0, 1.0], {"c": (0.0, 0.0)})], 256)
        r = si.analyze(b)
        self.assertAlmostEqual(r["direct"], math.pi, places=11)
        self.assertAlmostEqual(r["C_total"], math.pi, places=11)
        self.assertAlmostEqual(r["B_first"], 4 * math.pi, places=11)
        self.assertAlmostEqual(r["C_top"], -3 * math.pi, places=11)
        self.assertAlmostEqual(r["C_accel"], 0.0, places=12)

    def test_offset_cone(self):
        for a in (0.2, 0.5):
            b = si.Body("oc", [([0.0, 1.0], {"c": (a, 0.0)})], 512)
            r = si.analyze(b)
            self.assertAlmostEqual(r["direct"], si.offset_cone_closed(a), places=10)
            self.assertAlmostEqual(r["A_total"], si.offset_cone_closed(a), places=10)
            self.assertAlmostEqual(r["C_total"], si.offset_cone_closed(a), places=10)
            # hand value of the first term of (B): 4 pi - (3/2) pi a^4
            self.assertAlmostEqual(r["B_first"], 4 * math.pi - 1.5 * math.pi * a ** 4, places=10)

    def test_warped_cone_closed(self):
        # S_t = (1 - t^2) D (centred point top, s = t^2): J = int s'^3 (1 - s) dt * 2 pi = 2 pi * 8 * (1/4 - 1/6)
        b = si.Body("wc", [([0.0, 0.0, 1.0], {"c": (0.0, 0.0)})], 256)
        r = si.analyze(b)
        self.assertAlmostEqual(r["direct"], 2 * math.pi * 8 * (0.25 - 1.0 / 6.0), places=10)
        self.assertAlmostEqual(r["C_total"], r["direct"], places=10)
        self.assertGreater(r["C_accel"], 0.0)

    def test_hull_closed_forms(self):
        for l in (0.0, 0.25, 0.5553, 1.0):
            self.assertAlmostEqual(si.hull_segment_via_C(l), si.hull_segment_closed(l), places=12)

    def test_ridge(self):
        rd = si.ridge_numbers()
        self.assertAlmostEqual(rd["J_via_C"], 2.5 * math.pi - 16.0 / 3.0, places=12)
        self.assertAlmostEqual(rd["A_first"], 5 * math.pi / 8 - 4.0 / 3.0, places=12)
        self.assertLess(rd["A_first_jensen_bound"], rd["A_first"])

    def test_validity(self):
        for b in si.default_bodies(256):
            ok, why = b.check_valid()
            self.assertTrue(ok, b.name + ": " + why)
        bad = si.Body("bad", [([0.0, 1.0, -0.5], {"c": (0.0, 0.0)})], 64)
        self.assertFalse(bad.check_valid()[0])

    def test_identities_small_grid(self):
        b = si.Body("w", [([0.0, 0.0, 1.0], {"c": (0.1, -0.05), "p": 0.5, "q": 0.2, "phi": 0.3})], 1024)
        r = si.analyze(b)
        for k in ("A_total", "B_total", "C_total"):
            self.assertLess(abs(r[k] - r["direct"]) / r["direct"], 1e-9, k)
        self.assertGreaterEqual(r["min_accel_integrand"], -1e-12)


if __name__ == "__main__":
    unittest.main()
