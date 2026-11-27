# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for straddle.py (arm 4 of newton-tall-bodies).

Amendment 2 (AMENDMENT-2.md): test_encloses_point_value compared the interval value at the
binary apex float(A_LZ) with mp_value at the decimal apex mpf('0.5300674211893'), the same
apex-representation mismatch that failed arm 3's test on Inspiron. It now compares like with
like; two new tests check the graded +-1e-12 enclosure against the decimal-apex value and
that the gap is exactly the apex effect. Only this test file changed.
"""
import math
import unittest

import numpy as np
from scipy.integrate import quad

import conefix as cf
import straddle as st

A = cf.A_LZ


def random_straddle(rng):
    d = rng.uniform(0.01, st.D_MAX)
    lim = 1 - A * math.tan(d)
    delta = rng.uniform(1e-3, 0.9 * lim)
    return d, delta


def mp_at(d, delta, a_mp, dps=50):
    import mpmath
    mpmath.mp.dps = dps
    return st.straddle_generic(mpmath.mpf(float(d)), mpmath.mpf(float(delta)), a_mp, mpmath)["dJ"]


def quad_dJ(d, delta, a=A):
    """dJ_s assembled with scipy quadrature for both cone pieces (no closed forms)."""
    y = 1 - delta
    h = (1 - y * math.cos(d)) / (1 - a * math.sin(d))
    tri = (y * math.sin(d) + a * delta - a * (1 - math.cos(d))) * (1 - a * math.sin(d)) ** 2
    f = lambda s: (delta + 2 * y * math.sin(s / 2) ** 2) ** 3      # (1 - y cos s)^3  # noqa: E731
    cone_new = quad(f, -d, d, epsabs=0.0, epsrel=1e-13)[0] / (2 * h * h)
    old = quad(lambda t: (1 - a * math.cos(t)) ** 3, math.pi / 2 - d, math.pi / 2,
               epsabs=1e-16, epsrel=1e-14)[0]          # two half-cones of weight 1/2 each
    pi_t = a * y * (y / (1 - h)) ** 2
    return tri + cone_new + pi_t - old - a


class Evaluators(unittest.TestCase):
    def test_float_mp_quad_agree(self):
        rng = np.random.default_rng(11)
        for _ in range(25):
            d, delta = random_straddle(rng)
            m = float(st.mp_value(d, delta))
            f = st.straddle_float(d, delta)
            q = quad_dJ(d, delta)
            r = st.straddle_generic(d, delta, A, math)
            g, h = float(r["dJ"]), float(r["h"])
            self.assertAlmostEqual(f, m, delta=1e-14 + 1e-10 * abs(m), msg=f"d={d} delta={delta}")
            self.assertAlmostEqual(q, m, delta=1e-12, msg=f"d={d} delta={delta}")
            # the float closed form loses digits like 1e-16 / h^2 (why the optimiser uses quadrature)
            self.assertAlmostEqual(g, m, delta=1e-11 + 1e-14 / (h * h), msg=f"d={d} delta={delta}")

    def test_vectorised(self):
        d = np.array([[0.05, 0.1], [0.2, 0.01]])
        dl = np.array([[0.02, 0.1], [0.3, 1e-3]])
        V = st.straddle_float(d, dl)
        for i in range(2):
            for j in range(2):
                self.assertAlmostEqual(V[i, j], st.straddle_float(float(d[i, j]), float(dl[i, j])), delta=1e-16)

    def test_small_delta_float_stable(self):
        for d, delta in ((0.05, 1e-7), (0.003, 1e-6), (0.2, 1e-9)):
            m = float(st.mp_value(d, delta))
            self.assertAlmostEqual(st.straddle_float(d, delta), m, delta=1e-14 + 1e-9 * abs(m))

    def test_tiling_and_validity(self):
        rng = np.random.default_rng(12)
        for _ in range(10):
            d, delta = random_straddle(rng)
            chk = st.validity_float(d, delta)
            self.assertTrue(chk["ok"], chk)
            self.assertLess(abs(chk["tiling_error"]), 1e-14)

    def test_no_change_in_the_limits(self):
        # d -> 0 at fixed delta: P drops onto the flat face and the change vanishes at least
        # like d^2 (whether it is d^2 or d^3 is the pre-registered question S1, not tested here)
        v1, v2 = st.straddle_float(1e-3, 0.05), st.straddle_float(5e-4, 0.05)
        self.assertLess(abs(v1), 1e-7)
        self.assertGreater(v1 / v2, 3.5)
        self.assertLess(v1 / v2, 8.5)


class Geometry(unittest.TestCase):
    def test_point_on_both_tangent_planes_and_above_flat_face(self):
        rng = np.random.default_rng(13)
        for _ in range(10):
            d, delta = random_straddle(rng)
            _, y, h = st.straddle_point(d, delta)
            self.assertAlmostEqual(st.tangent_plane_height(math.pi / 2 - d, 0.0, y, A), h, places=13)
            self.assertAlmostEqual(st.tangent_plane_height(math.pi / 2 + d, 0.0, y, -A), h, places=13)
            self.assertGreater(h, 1 - y)          # strictly above the flat face z = 1 - y
            self.assertLess(h, 1.0)

    def test_point_only_cuts_the_replaced_planes(self):
        """P lies above T_t exactly for t in (pi/2 - d, pi/2] and below it on the rest of the
        conical arc, so only the replaced part of the body changes (PREREG-STRADDLE.md)."""
        d, delta = 0.12, 0.06
        _, y, h = st.straddle_point(d, delta)
        for t in np.linspace(cf.ALPHA_LZ, math.pi / 2 - d - 1e-6, 50):
            self.assertGreater(st.tangent_plane_height(t, 0.0, y, A), h)
        for t in np.linspace(math.pi / 2 - d + 1e-6, math.pi / 2, 50):
            self.assertLess(st.tangent_plane_height(t, 0.0, y, A), h)

    def test_body_points(self):
        pts = st.body_points(0.1, 0.05, [(0.1, 0.9, 0.2)])
        self.assertEqual(len(pts), 6)
        self.assertIn((-0.1, -0.9, 0.2), pts)


class Interval(unittest.TestCase):
    def test_encloses_point_value(self):
        """Amendment 2: interval and 50-digit value at the same (binary) apex."""
        import mpmath
        d, delta = 0.07, 0.04
        m = mp_at(d, delta, mpmath.mpf(A))
        enc = st.interval_straddle(d, delta, a_lo=A, a_hi=A)
        self.assertTrue(enc["checks"]["ok"], enc)
        slack = mpmath.mpf("1e-30")
        self.assertLessEqual(mpmath.mpf(enc["dJ_lower"]) - slack, m)
        self.assertGreaterEqual(mpmath.mpf(enc["dJ_upper"]) + slack, m)
        self.assertLess(float(enc["dJ_width"]), 1e-25)

    def test_graded_enclosure_contains_decimal_apex_value(self):
        import mpmath
        d, delta = 0.07, 0.04
        mpmath.mp.dps = 50
        m = mpmath.mpf(st.mp_value(d, delta))
        enc = st.interval_straddle(d, delta)
        self.assertTrue(enc["checks"]["ok"], enc)
        self.assertLessEqual(mpmath.mpf(enc["dJ_lower"]), m)
        self.assertGreaterEqual(mpmath.mpf(enc["dJ_upper"]), m)

    def test_apex_representation_explains_gap(self):
        import mpmath
        d, delta = 0.07, 0.04
        mpmath.mp.dps = 50
        a_bin, a_dec = mpmath.mpf(A), mpmath.mpf(repr(A))
        da = a_dec - a_bin
        self.assertLessEqual(abs(da), mpmath.mpf(2) ** -54)
        gap = mp_at(d, delta, a_dec) - mp_at(d, delta, a_bin)
        hstep = mpmath.mpf("1e-12")
        c1 = (mp_at(d, delta, a_bin + hstep) - mp_at(d, delta, a_bin - hstep)) / (2 * hstep)
        self.assertLessEqual(abs(gap - c1 * da), mpmath.mpf("1e-3") * abs(c1 * da) + mpmath.mpf("1e-40"))

    def test_apex_range(self):
        d, delta, r = 0.09, 0.05, 1e-6
        enc = st.interval_straddle(d, delta, a_lo=A - r, a_hi=A + r)
        self.assertTrue(enc["checks"]["ok"], enc)
        lo, hi = float(enc["dJ_lower"]), float(enc["dJ_upper"])
        for aa in (A - 0.5 * r, A, A + 0.5 * r):
            v = float(st.mp_value(d, delta, a=aa))
            self.assertLessEqual(lo, v)
            self.assertGreaterEqual(hi, v)
        self.assertLess(hi - lo, 1e-5)

    def test_chain_end(self):
        self.assertTrue(st.chain_end_ok(1.4, 0.1))
        self.assertFalse(st.chain_end_ok(math.pi / 2 - 0.1 + 1e-9, 0.1))


class IndependentEvaluators(unittest.TestCase):
    """The test body conv(disk U {(+-a, 0, 1)}) has the LZ structure near (0, +-1)."""

    D, DELTA = 0.2, 0.3          # a large modification, so the change is far above the check noise

    def test_verify_poly(self):
        try:
            import verify_poly as vp
        except ImportError:
            self.skipTest("verify_poly not available")
        base = [[A, 0.0, 1.0], [-A, 0.0, 1.0]]
        P = list(st.straddle_point(self.D, self.DELTA))
        c0 = vp.check(np.array(base), 0.0)
        c1 = vp.check(np.array(base + [P]), 0.0)
        self.assertAlmostEqual(c0["value"], st.test_body_base_value(), delta=1e-7)
        exact = float(st.mp_value(self.D, self.DELTA))
        self.assertAlmostEqual(c1["value"] - c0["value"], exact, delta=1e-7 + 1e-3 * abs(exact))

    def test_newton_hull(self):
        try:
            import newton_hull as nh
            import torch  # noqa: F401
        except ImportError:
            self.skipTest("newton_hull / torch not available")
        _, y, h = st.straddle_point(self.D, self.DELTA)
        prob = nh.Problem(k=2, delta=0.0, H=1.0)
        v0 = prob.value(np.array([[A, 0.0, 1.0]]))
        v1 = prob.value(np.array([[A, 0.0, 1.0], [y, math.pi / 2, h]]))
        self.assertAlmostEqual(v0, st.test_body_base_value(), delta=1e-12)
        self.assertAlmostEqual(v1 - v0, 2 * float(st.mp_value(self.D, self.DELTA)), delta=1e-11)


class Combined(unittest.TestCase):
    def test_chain_stays_left_of_straddle(self):
        import job_straddle as js
        rng = np.random.default_rng(14)
        for n in (1, 3, 8):
            x = rng.normal(size=2 + 2 * n + 2)
            d, delta, t, frac, _ = js.combined_unpack(x, n)
            self.assertLess(t[-1], math.pi / 2 - d)
            self.assertGreaterEqual(t[0], cf.T_LO)
            self.assertTrue(st.validity_float(d, delta)["ok"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
