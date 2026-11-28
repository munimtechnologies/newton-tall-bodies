# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for exact_hull.py (arm 6, AMENDMENT-5.md; fix and added class DominatedPoints,
AMENDMENT-6.md). No torch; nothing is skipped. The eight tests of AMENDMENT-5 are unchanged."""
import math
import unittest

import mpmath
import numpy as np

import exact_hull as eh


def screwdriver(a):
    """J_inf of conv(disk U {(+-a, 0, 1)}): pi - 4a + 3 pi a^2 / 2 - 4 a^3 / 3 (two half cones
    plus two flat triangles of area a with |grad u| = 1)."""
    a = mpmath.mpf(a)
    return mpmath.pi - 4 * a + 3 * mpmath.pi * a * a / 2 - 4 * a ** 3 / 3


def random_body(rng, n):
    pts = []
    while len(pts) < n:
        x, y = rng.uniform(-0.9, 0.9, 2)
        if x * x + y * y < 0.81:
            pts.append((float(x), float(y), float(rng.uniform(0.1, 1.0))))
    return pts


class ClosedForms(unittest.TestCase):
    def test_single_cone(self):
        for x, y, z in ((0.0, 0.0, 1.0), (0.53, 0.0, 1.0), (0.3, -0.4, 0.7)):
            r = eh.evaluate([(x, y, z)])
            exact = mpmath.pi * (1 + mpmath.mpf(1.5) * (mpmath.mpf(x) ** 2 + mpmath.mpf(y) ** 2)) / mpmath.mpf(z) ** 2
            with mpmath.workdps(60):
                self.assertLess(abs(r["value"] - exact), mpmath.mpf("1e-45"))
            self.assertEqual(r["n_cones"], 1)

    def test_screwdriver(self):
        for a in (0.3, 0.5300674211893, 0.55527052850223):
            r = eh.evaluate([(a, 0.0, 1.0), (-a, 0.0, 1.0)])
            with mpmath.workdps(60):
                self.assertLess(abs(r["value"] - screwdriver(a)), mpmath.mpf("1e-45"))
            self.assertEqual(r["n_t2"], 2)

    def test_cone_piece_matches_quadrature(self):
        with mpmath.workdps(40):
            pt = (mpmath.mpf(0.2), mpmath.mpf(-0.35), mpmath.mpf(0.6))
            v, a = eh.cone_piece(pt, mpmath.mpf(0.3), mpmath.mpf(2.1))
            q = mpmath.quad(lambda t: (1 - pt[0] * mpmath.cos(t) - pt[1] * mpmath.sin(t)) ** 3, [0.3, 2.1]) / (2 * pt[2] ** 2)
            qa = mpmath.quad(lambda t: (1 - pt[0] * mpmath.cos(t) - pt[1] * mpmath.sin(t)), [0.3, 2.1]) / 2
            self.assertLess(abs(v - q), mpmath.mpf("1e-30"))
            self.assertLess(abs(a - qa), mpmath.mpf("1e-30"))


class RandomBodies(unittest.TestCase):
    def test_tiling_precision_and_rotation(self):
        rng = np.random.default_rng(21)
        for n in (4, 7, 12):
            pts = random_body(rng, n)
            r = eh.evaluate_twice(pts)
            self.assertTrue(r["same_structure"])
            self.assertLess(r["precision_diff_float"], 1e-45)
            self.assertLess(abs(float(r["tiling_error"])), 1e-40)
            # a different start angle of the rim walk gives the same value
            r2 = eh.evaluate(pts, theta0="2.5")
            # rotating the body by a quarter turn (exact in binary) gives the same value
            rot = [(-y, x, z) for x, y, z in pts]
            r3 = eh.evaluate(rot)
            with mpmath.workdps(60):
                v = mpmath.mpf(r["value_str"])
                self.assertLess(abs(v - r2["value"]), mpmath.mpf("1e-40"))
                self.assertLess(abs(v - r3["value"]), mpmath.mpf("1e-40"))

    def test_against_verify_poly(self):
        import verify_poly as vp
        rng = np.random.default_rng(22)
        for n in (5, 9):
            pts = random_body(rng, n)
            ex = eh.evaluate(pts)["value_float"]
            chk = vp.check(np.array(pts), 0.0)
            self.assertLess(abs(chk["value"] - ex), 1e-8, msg=f"n={n}")

    def test_dihedral_images(self):
        pts = eh.dihedral_images([(0.5, 0.0, 1.0), (0.6, 0.3, 0.5)], 2)
        self.assertEqual(len(pts), 6)
        self.assertIn((0.5, 0.0, 1.0), pts)

    def test_rejects_inadmissible(self):
        with self.assertRaises(eh.ExactHullError):
            eh.evaluate([(1.2, 0.0, 0.5)])


class AgainstClosedFormChain(unittest.TestCase):
    """A tangent-plane chain on the cone with apex (a, 0, 1) (arm 3 geometry, designed
    near-tangent facets). The closed form is conefix.mp_value; the bodies are evaluated here
    from float points only."""

    def test_chain(self):
        import conefix as cf
        rng = np.random.default_rng(23)
        t = np.sort(rng.uniform(1.32, math.pi / 2 - 1e-3, 4))
        frac = rng.uniform(0.2, 0.8, 3)
        s = cf.abs_s(t, frac)
        a = cf.A_LZ
        base = eh.evaluate([(a, 0.0, 1.0)])
        body = eh.evaluate([(a, 0.0, 1.0)] + cf.chain_points(t, s))
        with mpmath.workdps(60):
            change = body["value"] - base["value"]
        dj = float(cf.mp_value(t, s))
        self.assertLess(abs(float(change) - dj), 1e-12)


class DominatedPoints(unittest.TestCase):
    """AMENDMENT-6.md: a point whose s_k never exceeds the current apex's must be skipped,
    and a point that exceeds it on the whole circle must be reported."""

    CONE = (0.1, 0.0, 1.0)
    LOW = (0.0, 0.0, 0.2)       # under the cone: u(0) = 1 - 0.1/1.1 > 0.2

    def test_next_entry_branches(self):
        with mpmath.workdps(60):
            cone = tuple(mpmath.mpf(v) for v in self.CONE)
            low = tuple(mpmath.mpf(v) for v in self.LOW)
            t, tie = mpmath.mpf("0.3"), mpmath.mpf(eh.TIE_T)
            self.assertIsNone(eh._next_entry(cone, low, t, tie))       # c = -40: never overtakes
            with self.assertRaises(eh.ExactHullError):
                eh._next_entry(low, cone, t, tie)                       # c = +40: dominates

    def test_hidden_point_leaves_value_unchanged(self):
        r1 = eh.evaluate([self.CONE])
        r2 = eh.evaluate([self.CONE, self.LOW])
        with mpmath.workdps(60):
            self.assertLess(abs(r1["value"] - r2["value"]), mpmath.mpf("1e-45"))
        self.assertEqual(r2["n_cones"], 1)
        self.assertEqual(r2["n_t2"], 0)

    def test_hidden_point_inside_screwdriver(self):
        a = 0.5300674211893
        base = [(a, 0.0, 1.0), (-a, 0.0, 1.0)]
        r = eh.evaluate(base + [(0.1, 0.2, 0.3), (-0.4, -0.1, 0.5)])
        with mpmath.workdps(60):
            self.assertLess(abs(r["value"] - screwdriver(a)), mpmath.mpf("1e-45"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
