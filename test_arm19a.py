# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Fast unit tests for arm19a.py (exact cases only).

Version 2 (AMENDMENT-19A-1.md): the only change from the file published in v0.9.18 is the constant in
test_hull_min. The first version compared J_HULL_MIN with a hand-typed 2.145185; the closed form at l_h gives
2.1451875869184254 (the same value arms 17a, 17s and 18a computed)."""
import math
import unittest

import numpy as np

import arm19a as A

PI = math.pi


class TestClosedForms(unittest.TestCase):
    def test_hull_min(self):
        self.assertAlmostEqual(A.L_HULL, 0.555271, places=6)
        self.assertAlmostEqual(A.J_HULL_MIN, 2.1451875869, places=9)
        # independent of the constant: l_h is the stationary point of pi - 4l + 1.5 pi l^2 - (4/3) l^3
        self.assertAlmostEqual(-4 + 3 * PI * A.L_HULL - 4 * A.L_HULL ** 2, 0.0, places=12)
        self.assertAlmostEqual(A.J_HULL_MIN, PI - 4 * A.L_HULL + 1.5 * PI * A.L_HULL ** 2
                               - (4.0 / 3.0) * A.L_HULL ** 3, places=12)

    def test_I1(self):
        self.assertAlmostEqual(A.I1(0.0), 2 * PI, places=14)
        th = np.linspace(0, 2 * PI, 200001)
        for m in (0.3, 1.0, -0.5):
            f = (1 - m * np.abs(np.cos(th))) ** 3
            self.assertAlmostEqual(np.trapezoid(f, th), A.I1(m), places=6)

    def test_JF(self):
        self.assertAlmostEqual(A.JF(0.0), 27 * PI / 32, places=14)
        th = np.linspace(0, 2 * PI, 400001)
        f = (1 - (0.5 * np.abs(np.cos(th))) ** (4 / 3)) ** 3
        self.assertAlmostEqual((27 / 64) * np.trapezoid(f, th), A.JF(0.5), places=6)


class TestTwoSchedule(unittest.TestCase):
    def test_hull(self):
        for l in (0.2, 0.5, 0.9):
            J, T2 = A.two_schedule_poly([0, 1], [0, l])
            self.assertAlmostEqual(J, A.hull(l)[2], places=12)
            self.assertAlmostEqual(T2, A.hull(l)[1], places=12)
            Jp, T2p, lp = A.two_schedule_pw(np.ones(7), np.full(7, l))
            self.assertAlmostEqual(Jp, A.hull(l)[2], places=12)
            self.assertAlmostEqual(lp, l, places=12)

    def test_examples(self):
        J, T2 = A.two_schedule_poly([0, 1], [0, 1, -0.5])
        self.assertAlmostEqual(J, 7 * PI / 4 - 16 / 5, places=12)
        self.assertAlmostEqual(T2, 13 * PI / 32 - 8 / 15, places=12)
        self.assertLess(T2, A.hull(0.5)[1])
        J, T2 = A.two_schedule_poly([0, 1], [0, 1, -0.6])
        self.assertAlmostEqual(T2, 327 * PI / 1250 - 236 / 625, places=12)
        self.assertAlmostEqual(J, 83 * PI / 50 - 5368 / 1875, places=12)
        J, T2 = A.two_schedule_poly([0, 1], [0, 1, -1])
        self.assertAlmostEqual(T2, -4 / 15, places=12)
        for bc in ([0, 1, -0.5], [0, 1, -0.6], [0, 1, -1]):
            self.assertTrue(A.two_schedule_poly_valid([0, 1], bc))
        self.assertFalse(A.two_schedule_poly_valid([0, 1], [0, 1.2]))   # b' > p'

    def test_gradient(self):
        rng = np.random.default_rng(3)
        N = 9
        x = np.r_[1 + 0.2 * rng.random(N), 0.3 + 0.2 * rng.random(N)]
        g = A.two_schedule_pw_grad(x[:N], x[N:])
        for i in range(2 * N):
            d = np.zeros(2 * N); d[i] = 1e-6
            fd = (A.two_schedule_pw((x + d)[:N], (x + d)[N:])[0]
                  - A.two_schedule_pw((x - d)[:N], (x - d)[N:])[0]) / 2e-6
            self.assertAlmostEqual(fd, g[i], places=6)

    def test_constraints_accept_hull(self):
        N = 10
        G, E, rhs = A.pw_constraints(N, l_fix=0.5)
        x = np.r_[np.ones(N), np.full(N, 0.5)]
        self.assertTrue(A.pw_feasible(x, G, E, rhs))
        G, E, rhs = A.pw_constraints(N, fix_A=True)
        self.assertTrue(A.pw_feasible(x, G, E, rhs))


class TestRuffle(unittest.TestCase):
    def test_closed_vs_quad(self):
        for k, eps in ((3, 0.125), (3, 0.07), (2, 0.1), (5, 0.04)):
            self.assertAlmostEqual(A.ruffle_J_quad(eps, k), A.ruffle_J_closed(eps, k), places=10)
        self.assertAlmostEqual(A.ruffle_J_quad(0.0, 3), 27 * PI / 32, places=12)

    def test_admissible_and_below_radial(self):
        self.assertTrue(A.ruffle_admissible(0.125, 3))
        self.assertFalse(A.ruffle_admissible(0.13, 3))
        self.assertLess(A.ruffle_J_closed(0.125, 3), 27 * PI / 32 - 0.025)


class TestPower(unittest.TestCase):
    def setUp(self):
        self.quad = A.tanh_sinh_quarter(1.0 / 64)

    def test_q1_is_hull(self):
        for l in (0.3, 0.7):
            T1, T2, J, _ = A.power_parts(1.0, l, self.quad)
            self.assertAlmostEqual(J, A.hull(l)[2], places=9)
            self.assertAlmostEqual(T1, A.hull(l)[0], places=9)

    def test_q43_T1_is_JF(self):
        for l in (0.3, 0.7):
            T1 = A.power_parts(4.0 / 3.0, l, self.quad)[0]
            self.assertAlmostEqual(T1, A.JF(l), places=9)

    def test_two_routes(self):
        for q in (1.2, 4.0 / 3.0):
            r = A.power_parts(q, 0.5, self.quad)
            self.assertAlmostEqual(r[2], r[3], places=7)


if __name__ == "__main__":
    unittest.main()
