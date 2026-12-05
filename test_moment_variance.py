# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Gate K0 of arm 15 (PREREG-ARM15.md): the moment-variance code against cases with known answers."""
import math
import unittest

import numpy as np

import gap_anatomy as ga
import moment_variance as mv

PI = math.pi


def frame(K):
    th = 2.0 * PI * np.arange(K) / K
    d = 2.0 * PI / K
    return np.cos(th), np.sin(th), math.cos(d), math.sin(d)


class TestBasics(unittest.TestCase):
    def test_monomials_and_families(self):
        self.assertEqual(len(mv.EXPS), 14)
        self.assertEqual(len(set(mv.EXPS)), 14)
        self.assertEqual(mv.SETS["G1"].shape, (14, 1))
        self.assertEqual(mv.SETS["G2"].shape, (14, 5))
        self.assertEqual(mv.SETS["G4"].shape, (14, 14))

    def test_gauss_legendre_weights(self):
        self.assertAlmostEqual(float(np.sum(mv.GL_W)), 2.0, places=14)

    def test_square_moments_exact(self):
        # K = 4 normals with h = 1: the square [-1, 1]^2. Boundary integral of |x|^2 is 32/3, polar moment 8/3.
        c, s, cd, sd = frame(4)
        h = np.ones(4)
        x, y, W, lc = mv.polygon_nodes(h, c, s, cd, sd)
        self.assertAlmostEqual(float(lc.sum()), 8.0, places=12)
        self.assertAlmostEqual(float(np.sum(W * (x * x + y * y))), 32.0 / 3.0, places=12)
        q = mv.level_quantities(h, np.ones(4), c, s, cd, sd)
        self.assertAlmostEqual(q["J0"], 8.0 / 3.0, places=12)
        self.assertAlmostEqual(q["V"], 0.0, places=14)
        self.assertAlmostEqual(q["B_G4"], 0.0, places=14)

    def test_disk_polar_moment(self):
        K = 4096
        c, s, cd, sd = frame(K)
        q = mv.level_quantities(np.ones(K), np.zeros(K), c, s, cd, sd)
        self.assertAlmostEqual(q["P"], 2 * PI, delta=1e-5)
        self.assertAlmostEqual(q["J0"], PI / 2, delta=1e-5)

    def test_quad_form_projection(self):
        rng = np.random.default_rng(15)
        Xm = rng.normal(size=(200, 4))
        d = rng.normal(size=200)
        b = Xm.T @ d
        R = Xm.T @ Xm
        val = mv.quad_form(b, R)
        proj = Xm @ np.linalg.lstsq(Xm, d, rcond=None)[0]
        self.assertAlmostEqual(val, float(proj @ proj), places=9)
        self.assertLessEqual(val, float(d @ d) + 1e-9)


class TestKnownBodies(unittest.TestCase):
    K, NT = 2048, 400

    def test_cone_has_no_variance(self):
        res, _ = mv.run_one(ga.cone_points(), self.K, self.NT)
        self.assertAlmostEqual(res["J"], PI, delta=2e-3)
        self.assertLess(abs(res["lemma_2mV"]), 1e-9)
        self.assertLess(abs(res["MOM_G4"]), 1e-9)
        self.assertTrue(res["order_ok"])

    def test_offset_apex_moments_capture_everything(self):
        a = 0.4
        res, _ = mv.run_one(ga.apex_points(a), self.K, self.NT)
        self.assertAlmostEqual(res["J"], PI * (1 + 1.5 * a * a), delta=3e-3)
        self.assertAlmostEqual(res["lemma_2mV"], PI * a * a, delta=3e-3)
        for n in mv.SET_NAMES:
            self.assertAlmostEqual(res["cap_lemma_" + n], 1.0, delta=1e-3)
        self.assertTrue(res["order_ok"])

    def test_polar_moment_transport_identity(self):
        # -dJ0/dt = int v |x|^2 dS on a body without kinks (offset apex), by central differences.
        K, Nt = 2048, 400
        t, HT, VT, h0, hz, zmax = mv.level_arrays(ga.apex_points(0.3), K, Nt)
        c, s, cd, sd = frame(K)
        q = [mv.level_quantities(HT[j], VT[j], c, s, cd, sd) for j in range(Nt)]
        J0 = np.array([r["J0"] for r in q])
        M2 = np.array([r["M2"] for r in q])
        dt = zmax / Nt
        fd = (J0[:-2] - J0[2:]) / (2 * dt)
        self.assertLess(float(np.max(np.abs(fd - M2[1:-1]))), 2e-3)

    def test_two_point_body_order_and_identity(self):
        pts = ga.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5)])
        res, _ = mv.run_one(pts, self.K, self.NT)
        self.assertTrue(res["order_ok"])
        self.assertLessEqual(res["MOM_G1"], res["MOM_G2"] + 1e-9)
        self.assertLessEqual(res["MOM_G2"], res["MOM_G4"] + 1e-9)
        self.assertLessEqual(res["MOM_G4"], res["lemma_2mV"] + 1e-9)
        self.assertLessEqual(res["lemma_2mV"], res["J_minus_H"] + 1e-9)
        self.assertLess(abs(res["identity_error"]), 5e-3)
        self.assertAlmostEqual(res["area_integral_w"], PI, delta=3e-3)

    def test_agrees_with_arm14_code(self):
        # Same body, same grid: J, H and the lemma term must match gap_anatomy.py (arm 14) closely.
        pts = ga.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5)])
        mine, _ = mv.run_one(pts, self.K, self.NT)
        theirs, _ = ga.run_one(pts, self.K, self.NT, with_bog=False)
        self.assertAlmostEqual(mine["J"], theirs["J"], delta=1e-9)
        self.assertAlmostEqual(mine["H"], theirs["H"], delta=1e-9)
        self.assertAlmostEqual(mine["lemma_2mV"], theirs["lemma_2mV"], delta=1e-8)


if __name__ == "__main__":
    unittest.main()
