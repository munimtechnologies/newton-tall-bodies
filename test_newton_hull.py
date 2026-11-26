# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
import math
import unittest

try:
    import numpy as np
    from scipy.integrate import quad
    import torch  # noqa: F401
    import newton_hull as nh
    HAVE = True
except Exception:  # pragma: no cover - lets a bare environment skip instead of fail
    HAVE = False


def screwdriver_jinf(a):
    return math.pi - 4 * a + 1.5 * math.pi * a * a - 4.0 / 3.0 * a ** 3


@unittest.skipUnless(HAVE, "numpy, scipy and torch are needed")
class TestExactPieces(unittest.TestCase):
    def test_centre_cone(self):
        for delta, z in ((1.0, 0.5), (1.0, 2.0), (0.0, 1.0)):
            prob = nh.Problem(k=1, delta=delta, H=max(z, 1.0))
            v = prob.value(np.array([[0.0, 0.0, z]]))
            self.assertAlmostEqual(v, math.pi / (delta + z * z), places=12)

    def test_offcentre_cone(self):
        x, z = 0.3, 0.7
        prob = nh.Problem(k=1, delta=1.0, H=1.0)
        v = prob.value(np.array([[x, 0.0, z]]))
        ref = quad(lambda t: 0.5 * (1 - x * math.cos(t)) ** 3 / ((1 - x * math.cos(t)) ** 2 + z * z),
                   0, 2 * math.pi, epsabs=1e-14, epsrel=1e-14)[0]
        self.assertAlmostEqual(v, ref, places=12)

    def test_screwdriver_closed_form(self):
        prob = nh.Problem(k=2, delta=0.0, H=1.0)
        for a in (0.2, 0.55527, 0.8):
            self.assertAlmostEqual(prob.value(np.array([[a, 0.0, 1.0]])), screwdriver_jinf(a), places=11)
        a_star = (3 * math.pi - math.sqrt(9 * math.pi ** 2 - 64)) / 8
        self.assertAlmostEqual(a_star, 0.55527, places=5)  # LWZ 2022: a ~ 0.55527
        self.assertAlmostEqual(screwdriver_jinf(a_star), 2.145, places=3)  # LWZ 2022: ~2.145

    def test_screwdriver_delta_one(self):
        a = 0.4
        prob = nh.Problem(k=2, delta=1.0, H=1.0)
        cone = quad(lambda t: 0.5 * (1 - a * math.cos(t)) ** 3 / ((1 - a * math.cos(t)) ** 2 + 1.0),
                    -math.pi / 2, math.pi / 2, epsabs=1e-14, epsrel=1e-14)[0]
        self.assertAlmostEqual(prob.value(np.array([[a, 0.0, 1.0]])), 2 * cone + a, places=11)

    def test_images(self):
        sym = nh.Sym(3)
        P, *_ = sym.images(np.array([[0.5, 0.0, 1.0]]))
        self.assertEqual(len(P), 3)
        P, *_ = sym.images(np.array([[0.5, 0.3, 1.0]]))
        self.assertEqual(len(P), 6)
        P, *_ = sym.images(np.array([[0.0, 0.3, 1.0]]))
        self.assertEqual(len(P), 1)


@unittest.skipUnless(HAVE, "numpy, scipy and torch are needed")
class TestRandomBodies(unittest.TestCase):
    def bodies(self, n=6, seed=1):
        rng = np.random.default_rng(seed)
        for _ in range(n):
            m = int(rng.integers(3, 9))
            yield np.c_[rng.uniform(0.0, 0.9, m), rng.uniform(0.0, math.pi / 2, m), rng.uniform(0.2, 1.0, m)]

    def test_area_tiling(self):
        prob = nh.Problem(k=2, delta=1.0, H=1.0)
        for params in self.bodies():
            P, *_ = prob.sym.images(params)
            st = nh.robust_structure(P)
            self.assertLess(abs(st.area_error), 1e-10)

    def test_gradient_matches_finite_differences(self):
        prob = nh.Problem(k=2, delta=1.0, H=1.0)
        params = next(iter(self.bodies(1, seed=7)))
        v, g, _ = prob.evaluate(params)
        x = params.ravel()
        h = 1e-6
        for idx in range(len(x)):
            xp, xm = x.copy(), x.copy()
            xp[idx] += h; xm[idx] -= h
            fd = (prob.value(xp) - prob.value(xm)) / (2 * h)
            self.assertLess(abs(fd - g[idx]), 1e-5 * max(1.0, abs(fd)), msg=f"coordinate {idx}")

    def test_independent_polyhedral_check(self):
        for delta in (1.0, 0.0):
            prob = nh.Problem(k=2, delta=delta, H=1.0)
            for params in self.bodies(3, seed=3):
                P, *_ = prob.sym.images(params)
                exact = prob.value(params)
                chk = nh.richardson_check(P, delta, levels=(1 << 11, 1 << 12, 1 << 13))
                self.assertLess(abs(chk["richardson"][-1] - exact), 1e-6 * max(1.0, exact))

    def test_optimiser_does_not_increase(self):
        prob = nh.Problem(k=2, delta=0.0, H=1.0)
        a = 0.555
        params = np.array([[a, 0.0, 1.0]])
        params = prob.refine(params, eps=1e-3)
        v0 = prob.value(params)
        p1, v1 = prob.optimise(params, maxiter=40, time_limit=60)
        self.assertLessEqual(v1, v0 + 1e-12)


if __name__ == "__main__":
    unittest.main()
