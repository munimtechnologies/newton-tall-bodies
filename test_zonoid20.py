# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Fast unit tests for zonoid20.py (exact cases and plumbing only)."""
import math
import unittest

import numpy as np

import zonoid20 as Z

PI = math.pi


def hull_Y(fam, N, l, cls=0):
    Y = np.zeros((fam.C + 1, N))
    Y[0] = 1.0
    Y[1 + cls] = l
    return Y


class TestEvaluator(unittest.TestCase):
    def test_constants(self):
        self.assertAlmostEqual(Z.L_HULL, 0.555271, places=6)
        self.assertAlmostEqual(Z.J_HULL_MIN, 2.1451875869, places=9)
        self.assertAlmostEqual(Z.hull_parts(1.0)[2], 5 * PI / 2 - 16.0 / 3.0, places=12)

    def test_mesh_nested(self):
        e, e2 = Z.mesh(12), Z.mesh(24)
        self.assertEqual(e[0], 0.0)
        self.assertEqual(e[-1], 1.0)
        self.assertTrue(np.all(np.diff(e) > 0))
        self.assertTrue(np.allclose(e2[::2], e, atol=1e-15))

    def test_hull_any_direction(self):
        e = Z.mesh(12)
        for M, sym, cls in ((1, True, 0), (2, True, 0), (4, True, 0), (4, False, 1), (3, False, 2), (5, False, 3)):
            fam = Z.Family(M, symmetric=sym)
            for l in (0.3, 0.7):
                Y = hull_Y(fam, 12, l, cls)
                self.assertAlmostEqual(fam.J(Y, e), Z.hull_parts(l)[2], places=11)
                T1, T2 = fam.split(Y, e)
                self.assertAlmostEqual(T1, Z.hull_parts(l)[0], places=11)
                self.assertAlmostEqual(T2, Z.hull_parts(l)[1], places=11)

    def test_two_schedule_examples_converge(self):
        # E1 of NOTE-ARM19: p = t, b = t - t^2/2, J = 7 pi/4 - 16/5 (piecewise-linear b converges to it)
        fam = Z.Family(1)
        errs = []
        for N in (100, 400):
            e = Z.mesh(N)
            Y = Z.slopes_from_profiles(e, lambda t: t, [lambda t: t - 0.5 * t * t])
            errs.append(abs(fam.J(Y, e) - (7 * PI / 4 - 16.0 / 5.0)))
        self.assertLess(errs[1], 1e-4)
        self.assertLess(errs[1], errs[0] / 4)

    def test_closed_form_M2(self):
        rng = np.random.default_rng(1)
        fam = Z.Family(2)
        e = Z.mesh(9)
        for _ in range(4):
            A = 0.8 + 0.4 * rng.random(9)
            B = 0.5 * rng.random(9) - 0.1
            C = 0.4 * rng.random(9) - 0.2
            self.assertAlmostEqual(fam.J(np.array([A, B, C]), e), Z.closed_M2(A, B, C, e), places=11)

    def test_split_identity(self):
        rng = np.random.default_rng(2)
        e = Z.mesh(10)
        for M, sym in ((2, True), (4, True), (8, True), (3, False), (5, False)):
            fam = Z.Family(M, symmetric=sym)
            Y = np.vstack([0.8 + 0.4 * rng.random((1, 10)), 0.3 * rng.random((fam.C, 10)) - 0.1])
            T1, T2 = fam.split(Y, e)
            self.assertAlmostEqual(fam.J(Y, e), T1 + T2, places=10)

    def test_symmetric_equals_full(self):
        rng = np.random.default_rng(3)
        e = Z.mesh(7)
        fs, ff = Z.Family(4, symmetric=True), Z.Family(4, symmetric=False)
        Ys = np.vstack([0.9 + 0.2 * rng.random((1, 7)), 0.2 * rng.random((fs.C, 7))])
        Yf = np.vstack([Ys[0], Ys[1:][fs.cmap]])
        self.assertAlmostEqual(fs.J(Ys, e), ff.J(Yf, e), places=11)

    def test_gradient(self):
        rng = np.random.default_rng(4)
        e = Z.mesh(6)
        for M in (1, 2, 4):
            fam = Z.Family(M)
            Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.2 * rng.random((fam.C, 6))])
            g = fam.J_grad(Y, e)[1].ravel()
            y = Y.ravel()
            for i in range(len(y)):
                d = np.zeros(len(y))
                d[i] = 1e-6
                fd = (fam.J((y + d).reshape(Y.shape), e) - fam.J((y - d).reshape(Y.shape), e)) / 2e-6
                self.assertAlmostEqual(fd, g[i], places=6)

    def test_embed_and_refine(self):
        rng = np.random.default_rng(5)
        e = Z.mesh(8)
        f4, f8 = Z.Family(4), Z.Family(8)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, 8)), 0.2 * rng.random((f4.C, 8))])
        J = f4.J(Y, e)
        self.assertAlmostEqual(f8.J(f8.embed_from(f4, Y), e), J, places=11)
        self.assertAlmostEqual(f4.J(Z.refine(Y), Z.mesh(16)), J, places=11)


class TestAdmissibility(unittest.TestCase):
    def test_min_over_theta(self):
        rng = np.random.default_rng(6)
        for M, sym in ((1, True), (2, True), (4, True), (8, True), (3, False)):
            fam = Z.Family(M, symmetric=sym)
            fine = fam.absmat(np.linspace(0.0, PI, 20161))
            for _ in range(20):
                c = rng.normal(size=fam.C)
                exact = fam.min_over_theta(np.r_[0.3, c])
                brute = 0.3 + float(np.min(-(fine @ c)))
                self.assertLessEqual(exact, brute + 1e-12)
                self.assertAlmostEqual(exact, brute, places=6)

    def test_conservative_rows_are_sufficient(self):
        rng = np.random.default_rng(7)
        for M, sym in ((1, True), (2, True), (4, True), (8, True), (16, True), (3, False)):
            fam = Z.Family(M, symmetric=sym)
            ang, kappa = fam.angle_grid()
            Am = fam.absmat(ang)
            for _ in range(30):
                c = rng.normal(size=fam.C)
                m = Am @ c
                a_star = float(np.max(np.maximum(m, m / kappa)))
                self.assertGreaterEqual(fam.min_over_theta(np.r_[a_star, c]), -1e-12)

    def test_hull_is_admissible_and_bad_bodies_are_not(self):
        e = Z.mesh(8)
        for M in (1, 2, 4):
            fam = Z.Family(M)
            Gm, cvec, E, rhs = fam.constraints(e)
            Y = hull_Y(fam, 8, 0.5)
            self.assertGreaterEqual(fam.admissibility(Y, e), -1e-12)
            self.assertTrue(np.all(Gm @ Y.ravel() + cvec >= -1e-12))
            self.assertTrue(np.allclose(E @ Y.ravel(), rhs, atol=1e-12))
            bad = Y.copy()
            bad[1, 0] = 1.2                      # the axis front would move outwards at the base
            self.assertLess(fam.admissibility(bad, e), -0.1)
            self.assertFalse(np.all(Gm @ bad.ravel() + cvec >= -1e-12))
            bad = Y.copy()
            bad[0, 4:] = 0.8                     # fronts slow down: not concave (and p(1) != 1)
            self.assertLess(fam.admissibility(bad, e), -0.01)
            self.assertFalse(np.all(Gm @ bad.ravel() + cvec >= -1e-12))
            if fam.C > 1:
                bad = Y.copy()
                bad[2] = 0.1                     # a second segment survives at the top
                self.assertLess(fam.admissibility(bad, e), -0.01)
                self.assertFalse(np.allclose(E @ bad.ravel(), rhs, atol=1e-9))

    def test_starts_are_admissible(self):
        rng = np.random.default_rng(8)
        e = Z.mesh(10)
        for M in (1, 2, 4, 8):
            fam = Z.Family(M)
            Gm, cvec, E, rhs = fam.constraints(e)
            for l0 in (0.45, Z.L_HULL, 0.65):
                for name, Y in Z.start_bodies(fam, e, l0, rng, 3):
                    self.assertGreaterEqual(fam.admissibility(Y, e), -1e-10, msg=name)
                    self.assertGreaterEqual(float(np.min(Gm @ Y.ravel() + cvec)), -1e-10, msg=name)
                    self.assertTrue(np.allclose(E @ Y.ravel(), rhs, atol=1e-10), msg=name)


class TestOptimiser(unittest.TestCase):
    def test_radial_control(self):
        J5, ok5, _ = Z.radial_control(5)
        J10, ok10, _ = Z.radial_control(10)
        self.assertTrue(ok5 and ok10)
        self.assertGreaterEqual(J10, Z.RADIAL - 1e-9)
        self.assertLess(J10, J5)
        self.assertLess(J10, Z.RADIAL + 0.05)

    def test_smoke_optimise(self):
        fam = Z.Family(1)
        e = Z.mesh(8)
        rng = np.random.default_rng(9)
        best, runs = Z.optimise(fam, e, Z.start_bodies(fam, e, 0.5, rng, 1), maxiter=200)
        self.assertIsNotNone(best)
        self.assertLessEqual(best["J"], Z.hull_parts(0.5)[2] + 1e-12)
        self.assertGreaterEqual(best["slack"], -1e-8)
        self.assertLess(best["split_error"], 1e-9)
        self.assertGreaterEqual(best["J"], 1.459)     # the proved floor


if __name__ == "__main__":
    unittest.main()
