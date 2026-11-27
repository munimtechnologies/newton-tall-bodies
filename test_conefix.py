# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for conefix.py (arm 3 of newton-tall-bodies)."""
import math
import unittest

import numpy as np
from scipy.integrate import quad

import conefix as cf


def random_chain(rng, n, lo=1.35, hi=math.pi / 2 - 1e-3):
    t = np.sort(rng.uniform(lo, hi, n + 1))
    frac = rng.uniform(0.1, 0.9, n)
    return t, frac


class ClosedForms(unittest.TestCase):
    def test_cone_value_matches_quadrature(self):
        rng = np.random.default_rng(1)
        for _ in range(20):
            r, ph = rng.uniform(0, 0.9), rng.uniform(0, 2 * math.pi)
            px, py = r * math.cos(ph), r * math.sin(ph)
            h = rng.uniform(0.05, 1.0)
            ta = rng.uniform(-3, 3)
            tb = ta + rng.uniform(1e-3, 2.0)
            ref = quad(lambda t: 0.5 * (1 - px * math.cos(t) - py * math.sin(t)) ** 3 / h ** 2,
                       ta, tb, epsabs=1e-15, epsrel=1e-14)[0]
            self.assertAlmostEqual(cf.cone_value(px, py, h, ta, tb, M=math), ref, delta=1e-13 * max(1, abs(ref)))

    def test_cone_area_matches_quadrature(self):
        px, py, ta, tb = 0.3, -0.2, 0.4, 1.9
        ref = quad(lambda t: 0.5 * (1 - px * math.cos(t) - py * math.sin(t)), ta, tb)[0]
        self.assertAlmostEqual(cf.cone_area(px, py, ta, tb, M=math), ref, places=13)

    def test_full_cone_value(self):
        a = cf.A_LZ
        self.assertAlmostEqual(cf.cone_value(a, 0.0, 1.0, 0.0, 2 * math.pi, M=math),
                               math.pi * (1 + 1.5 * a * a), places=13)


class ChainEvaluators(unittest.TestCase):
    def test_vectorised_generic_and_mpmath_agree(self):
        rng = np.random.default_rng(2)
        for n in (1, 2, 5, 17):
            t, frac = random_chain(rng, n)
            v = cf.delta_vec(t, frac)
            s = cf.abs_s(t, frac)
            g = float(cf.chain_generic(t, s)["dJ"])
            m = float(cf.mp_value(t, s))
            self.assertAlmostEqual(v, g, delta=1e-15)
            self.assertAlmostEqual(v, m, delta=1e-15)

    def test_validity_and_tiling(self):
        rng = np.random.default_rng(3)
        t, frac = random_chain(rng, 8)
        chk = cf.validity_float(t, cf.abs_s(t, frac))
        self.assertTrue(chk["ok"], chk)
        self.assertLess(abs(chk["tiling_error"]), 1e-13)

    def test_points_lie_on_two_tangent_planes(self):
        rng = np.random.default_rng(4)
        t, frac = random_chain(rng, 4)
        s = cf.abs_s(t, frac)
        a = cf.A_LZ
        for i, (x, y, h) in enumerate(cf.chain_points(t, s)):
            for tt in (t[i], t[i + 1]):
                plane = (1 - math.cos(tt) * x - math.sin(tt) * y) / (1 - a * math.cos(tt))
                self.assertAlmostEqual(plane, h, places=13)
            # strictly above the original cone: the cone height at (x, y) is linear along
            # the ray from the apex (a, 0) through (x, y) to the rim
            ang = math.atan2(y, x - a)
            dx = math.cos(ang)
            pb = a * dx
            lam = -pb + math.sqrt(pb * pb - (a * a - 1))
            cone_h = 1 - math.hypot(x - a, y) / lam
            self.assertGreater(h, cone_h)

    def test_interval_encloses_float(self):
        rng = np.random.default_rng(5)
        t, frac = random_chain(rng, 3)
        s = cf.abs_s(t, frac)
        v = float(cf.chain_generic(t, s)["dJ"])
        enc = cf.interval_enclosure(t, s, a_lo=cf.A_LZ, a_hi=cf.A_LZ)
        self.assertTrue(enc["checks"]["ok"], enc)
        self.assertLessEqual(float(enc["dJ_lower"]) - 1e-24, v)
        self.assertGreaterEqual(float(enc["dJ_upper"]) + 1e-24, v)
        self.assertLess(float(enc["dJ_width"]), 1e-25)

    def test_symmetric_copies(self):
        c = cf.all_symmetric_copies([(0.1, 0.9, 0.2)])
        self.assertEqual(len(c), 4)
        self.assertIn((-0.1, -0.9, 0.2), c)


class AgreesWithLWZ(unittest.TestCase):
    """LWZ 2022: a depth change of order eps^2 changes the resistance by c eps^3."""

    def test_cubic_scaling(self):
        for (x0, y0, M1) in ((0.0, 0.0, 0.5), (0.0, 0.53, 0.4), (0.3, 0.6, 0.3)):
            v = []
            for eps in (0.004, 0.002):
                t, s, _ = cf.lwz_frame_bump(x0, y0, M1, eps)
                v.append(float(cf.chain_generic(t, s, p0=(x0, y0))["dJ"]))
            self.assertAlmostEqual(v[0] / v[1], 8.0, delta=0.05)

    def test_leading_order(self):
        for (x0, y0, M1) in ((0.0, 0.0, 0.5), (0.0, 0.53, 0.4), (0.3, 0.6, 0.3), (0.05, 0.52, 0.6)):
            for eps in (0.004, 0.002):
                t, s, p1 = cf.lwz_frame_bump(x0, y0, M1, eps)
                r = cf.chain_generic(t, s, p0=(x0, y0))
                px, py, h = r["points"][0]
                self.assertAlmostEqual(px, p1[0], places=12)
                self.assertAlmostEqual(py, p1[1], places=12)
                self.assertAlmostEqual(h, M1 + eps * eps * (1 - M1), places=12)
                lead = cf.lwz_leading(x0, y0, M1, eps)
                self.assertAlmostEqual(float(r["dJ"]) / lead, 1.0, delta=1e-2,
                                       msg=f"x0={x0} y0={y0} M1={M1} eps={eps}")

    def test_sign_follows_theorem_6_on_lz_cone(self):
        # Z0 < 0 (improvable) iff 2 a sin(phi + pi/6) < 1, i.e. phi > ~1.386 for a = 0.53
        for c, sign in ((1.50, -1), (1.55, -1), (1.31, 1)):
            t = [c - 0.005, c + 0.005]
            dj = cf.delta_vec(t, [0.5])
            self.assertEqual(np.sign(dj), sign, f"centre {c}: dJ = {dj}")


class AgreesWithNewtonHull(unittest.TestCase):
    """Independent evaluator: newton_hull.py on the pure cone body conv(disk U P0)."""

    def test_newton_hull_difference(self):
        try:
            import newton_hull as nh  # noqa: F401
            import torch  # noqa: F401
        except ImportError:
            self.skipTest("newton_hull / torch not available")
        import job_conefix as jc
        rng = np.random.default_rng(6)
        t, frac = random_chain(rng, 3, lo=1.40)
        s = cf.abs_s(t, frac)
        res = jc.newton_hull_check(t, s)
        self.assertLess(abs(res["base_minus_exact"]), 1e-12, res)
        self.assertLess(abs(res["nh_minus_closed_form"]), 1e-11, res)


if __name__ == "__main__":
    unittest.main(verbosity=2)
