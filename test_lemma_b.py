#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for lemma_b.py (arm 13a, PREREG-ARM13A.md). Pure Python. Run: python -m unittest -v test_lemma_b

Every numeric tolerance below is a quadrature or float tolerance; no test threshold is a guess about the
answer. The reference numbers 1.019647, 1.529163, 2.600041 and 0.691746 are the printed output of
check_inradius_note.py (results-inradius/stdout.txt), an independent earlier implementation.
"""
import math
import random
import unittest

import lemma_b as L

PI = math.pi
C_SEG = PI / 4.0


def hull_I(c=C_SEG):
    return 4.0 * (PI / 2.0 - 3.0 * c + 3.0 * PI * c * c / 4.0 - 2.0 * c ** 3 / 3.0)


def hull_true(t):
    """True J_t of the hull of the disk and the centred segment of half-length pi/4 (the ceiling body)."""
    return (1.0 - t) * hull_I() + 4.0 * t * C_SEG


def ceiling_law(t):
    return L.Law(PI * (1.0 - t), PI * (2.0 - t), 1.0 - t)


ANCHOR0 = [(0.0, 1.0)]


def random_polygon(rng, k):
    """Random convex polygon inside the unit disk with the origin strictly inside; returns (h_i, L_i) per edge."""
    while True:
        pts = []
        for _ in range(k):
            a = rng.uniform(0.0, 2.0 * PI)
            r = rng.uniform(0.15, 1.0)
            pts.append((r * math.cos(a), r * math.sin(a)))
        pts = sorted(set(pts))
        if len(pts) < 3:
            continue

        def cross(o, a, b):
            return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
        lower, upper = [], []
        for p in pts:
            while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
                lower.pop()
            lower.append(p)
        for p in reversed(pts):
            while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
                upper.pop()
            upper.append(p)
        hull = lower[:-1] + upper[:-1]  # counter-clockwise
        if len(hull) < 3:
            continue
        edges = []
        ok = True
        for i in range(len(hull)):
            a, b = hull[i], hull[(i + 1) % len(hull)]
            dx, dy = b[0] - a[0], b[1] - a[1]
            ln = math.hypot(dx, dy)
            nx, ny = dy / ln, -dx / ln  # outward normal for a counter-clockwise polygon
            h = nx * a[0] + ny * a[1]
            if h <= 1e-3:
                ok = False
                break
            edges.append((h, ln))
        if ok:
            return edges


class Psi(unittest.TestCase):
    def test_values_and_shape(self):
        self.assertAlmostEqual(L.psi(3.0, 0.0), -2.0, places=12)   # lambda = 1
        self.assertAlmostEqual(L.psi(3.0, 2.0), 8.0 - 6.0, places=12)
        self.assertAlmostEqual(L.psi(-2.0, 1.5), 3.375 + 3.0, places=12)
        self.assertEqual(L.psi(0.0, 0.0), 0.0)
        for kappa in (-5.0, 0.0, 0.7, 4.0):
            xs = [0.05 * i for i in range(60)]
            vals = [L.psi(kappa, x) for x in xs]
            for i in range(1, len(xs)):
                self.assertGreaterEqual(vals[i], vals[i - 1] - 1e-12)
            for i in range(1, len(xs) - 1):
                self.assertLessEqual(vals[i], 0.5 * (vals[i - 1] + vals[i + 1]) + 1e-12)
            # psi_kappa(x) <= v^3 - kappa v for every v >= x (definition as a minimum)
            for x in xs[::7]:
                for v in (x, x + 0.1, x + 1.0, x + 3.0):
                    self.assertLessEqual(L.psi(kappa, x), v ** 3 - kappa * v + 1e-12)


class LawTests(unittest.TestCase):
    def test_mass_mean_interior(self):
        for (A, P, rho) in [(PI * 0.5, PI * 1.5, 0.5), (1.0, 4.5, 0.2), (0.3, 4.1, 0.05), (2.5, 6.0, 0.75)]:
            law = L.Law(A, P, rho)
            self.assertEqual(law.regime, "interior", (A, P, rho))
            nodes = law.nodes(4000, "mid")
            mass = sum(m for _h, m in nodes)
            mean = sum(h * m for h, m in nodes)
            self.assertAlmostEqual(mass, P, delta=1e-9 * P)
            self.assertAlmostEqual(mean, 2.0 * A, delta=1e-6 * A)
            self.assertLessEqual(law.m, 1.0 + 1e-12)
            self.assertGreaterEqual(L.mean_sum(law.U, law.rho, P), 2.0 * A)  # rounded towards the larger mean

    def test_clamps(self):
        low = L.Law(0.5, 4.0, 0.3)          # rho P = 1.2 >= 2A = 1.0
        self.assertEqual(low.regime, "low")
        self.assertEqual(low.U, 0.0)
        M = L.max_mean(0.2, 3.0)
        high = L.Law(0.6 * M, 3.0, 0.2)     # 2A = 1.2 M > M
        self.assertEqual(high.regime, "high")
        self.assertAlmostEqual(L.mean_sum(high.U, 0.2, 3.0), M, places=12)

    def test_max_mean_monotone(self):
        for rho in (0.01, 0.1, 0.3, 0.6, 0.9):
            prev = -1.0
            for P in [0.25 * i for i in range(1, 30)]:
                M = L.max_mean(rho, P)
                self.assertGreaterEqual(M, prev - 1e-12)
                prev = M
        for P in (0.5, 2.0, 4.0, 6.2):
            prev = -1.0
            for rho in [0.02 * i for i in range(1, 50)]:
                M = L.max_mean(rho, P)
                self.assertGreaterEqual(M, prev - 1e-12)
                prev = M

    def test_lower_sum_refines_upward(self):
        law = ceiling_law(0.5)
        f = lambda h: ((1.0 - h) / 0.5) ** 3
        a = L.lower_integral(law, f, 400)
        b = L.lower_integral(law, f, 4000)
        mid = L.integrate(law, f, 8000, "mid")
        self.assertLessEqual(a, b + 1e-12)
        self.assertLessEqual(b, mid + 1e-9)


class Levels(unittest.TestCase):
    def test_cone_level_is_exact(self):
        for t in (0.2, 0.5, 0.8):
            law = L.Law(PI * (1.0 - t) ** 2, 2.0 * PI * (1.0 - t), 1.0 - t)
            gam = L.gamma_fn(t, ANCHOR0 + [(0.5 * t, 1.0 - 0.5 * t)])
            w = 2.0 * PI * (1.0 - t)
            truth = 2.0 * PI * (1.0 - t)
            cost, _lam = L.level_primal(law, gam, w)
            self.assertAlmostEqual(cost, truth, delta=1e-6 * truth)
            d = L.level_dual(law, gam, w, 0.0)
            self.assertLessEqual(d, truth + 1e-9)
            self.assertAlmostEqual(d, truth, delta=1e-5 * truth)

    def test_ceiling_reproduces_check_inradius(self):
        for t, ref in ((0.1, 1.019647), (0.5, 1.529163), (0.9, 2.600041)):
            cost, _lam = L.level_primal(ceiling_law(t), L.gamma_fn(t, ANCHOR0), PI)
            self.assertAlmostEqual(cost, ref, delta=5e-6, msg="t=%s" % t)
        self.assertAlmostEqual(ceiling_law(0.5).m, 0.691746, delta=2e-6)

    def test_hull_level_between_holder_and_truth(self):
        for t in (0.1, 0.35, 0.65, 0.9):
            cost, _lam = L.level_primal(ceiling_law(t), L.gamma_fn(t, ANCHOR0), PI)
            holder = PI ** 3 / (PI * (2.0 - t)) ** 2
            self.assertGreaterEqual(cost, holder - 1e-9)
            self.assertLessEqual(cost, hull_true(t) + 1e-9)

    def test_duality(self):
        t = 0.5
        law = ceiling_law(t)
        gam = L.gamma_fn(t, ANCHOR0)
        w = 1.2 * PI  # int Gamma dmu = pi < w, so the water level lambda is positive (and below max Gamma = 1)
        p, lam = L.level_primal(law, gam, w, n=20000)
        self.assertGreater(lam, 0.0)
        for kappa in (-10.0, -1.0, 0.0, 0.5, 1.0, 2.0, 3.0 * lam * lam, 5.0, 20.0):
            self.assertLessEqual(L.level_dual(law, gam, w, kappa, n=2000), p + 1e-7)
        d_coarse = L.level_dual(law, gam, w, 3.0 * lam * lam, n=2000)
        d_fine = L.level_dual(law, gam, w, 3.0 * lam * lam, n=20000)
        self.assertLessEqual(d_coarse, d_fine + 1e-9)
        self.assertAlmostEqual(d_fine, p, delta=1e-3 * p)


class Polygons(unittest.TestCase):
    """Lemma 3 (flat contact) and B1 (mu* is cx-smallest) on random convex polygons."""

    def test_lemma3_and_b1(self):
        rng = random.Random(20261130)
        t = 0.5
        gfuns = []
        for a in (0.3, 0.6, 0.9, 1.0):
            for p in (1, 2, 3):
                gfuns.append(lambda h, a=a, p=p: max(0.0, a - h) ** p)
        gam = L.gamma_fn(t, ANCHOR0)
        for kappa in (-2.0, 0.0, 2.0):
            gfuns.append(lambda h, kappa=kappa: L.psi(kappa, gam(h)))
        for trial in range(120):
            edges = random_polygon(rng, rng.randint(3, 12))
            rho = min(h for h, _ in edges)
            P = sum(ln for _, ln in edges)
            A = 0.5 * sum(h * ln for h, ln in edges)
            for j in range(41):
                eta = rho + (1.0 - rho) * j / 40.0
                mass = sum(ln for h, ln in edges if h <= eta)
                need = min(P, 2.0 * math.sqrt(max(0.0, eta * eta - rho * rho)))
                self.assertGreaterEqual(mass, need - 1e-12, "Lemma 3, trial %d eta %.4f" % (trial, eta))
            law = L.Law(A, P, rho)
            self.assertIn(law.regime, ("interior", "low"), "trial %d" % trial)
            for gi, g in enumerate(gfuns):
                lhs = sum(g(h) * ln for h, ln in edges)
                rhs = L.integrate(law, g, 1500, "mid")
                self.assertGreaterEqual(lhs, rhs - 1e-5 * (1.0 + abs(rhs)), "B1, trial %d g %d" % (trial, gi))


class Monotone(unittest.TestCase):
    """Lemma B': int (g - psi(0)) dmu~ is nonincreasing in A and rho and nondecreasing in P, across regimes."""

    def phi(self, A, P, rho, kappa, gam):
        p0 = L.psi(kappa, 0.0)
        return L.integrate(L.Law(A, P, rho), lambda h: L.psi(kappa, gam(h)) - p0, 1500, "mid")

    def test_monotone(self):
        gam = L.gamma_fn(0.5, ANCHOR0)
        tol = 1e-6
        for kappa in (0.0, 1.0):
            for rho in (0.05, 0.3, 0.6):
                for P in (1.5, 3.5, 6.0):
                    vals = [self.phi(a, P, rho, kappa, gam) for a in [0.1 * i for i in range(1, 30)]]
                    for i in range(1, len(vals)):
                        self.assertLessEqual(vals[i], vals[i - 1] + tol, ("A", kappa, rho, P, i))
            for A in (0.4, 1.2, 2.5):
                for P in (1.5, 3.5, 6.0):
                    vals = [self.phi(A, P, r, kappa, gam) for r in [0.03 * i for i in range(1, 30)]]
                    for i in range(1, len(vals)):
                        self.assertLessEqual(vals[i], vals[i - 1] + tol, ("rho", kappa, A, P, i))
                for rho in (0.05, 0.3, 0.6):
                    vals = [self.phi(A, p, rho, kappa, gam) for p in [0.25 * i for i in range(1, 26)]]
                    for i in range(1, len(vals)):
                        self.assertGreaterEqual(vals[i], vals[i - 1] - tol, ("P", kappa, A, rho, i))


KAPPAS_SMALL = [-3.0, -0.3, 0.0, 0.3, 1.0, 3.0]


def path_cells(Afun, N, kappas, nP=8, n_sub=2, nq=60):
    """Cell bounds along a path with rho(t) = 1 - t (cone and ceiling path), anchors as in arm 13a."""
    out = []
    rho = lambda t: 1.0 - t
    for k in range(N):
        t0, t1 = k / float(N), (k + 1) / float(N)
        anchors = [(0.0, 1.0)]
        slope = 0.0
        if k >= 1:
            tm = (k - 1) / float(N)
            anchors += [(tm, rho(tm)), (t0, rho(t0))]
            slope = (rho(tm) - rho(t0)) * N
        A0, A1 = Afun(t0), Afun(t1)
        out.append(L.cell_bound(t0, t1, A1, A0, A0 - A1, A0 - A1, rho(t1), rho(t0), slope, anchors, kappas,
                                nP=nP, n_sub=n_sub, nq=nq))
    return out


class Cells(unittest.TestCase):
    def test_cone_cells_below_truth(self):
        N = 5
        vals = path_cells(lambda t: PI * (1.0 - t) ** 2, N, KAPPAS_SMALL)
        for k, v in enumerate(vals):
            t0, t1 = k / float(N), (k + 1) / float(N)
            truth = PI * ((1.0 - t0) ** 2 - (1.0 - t1) ** 2)
            self.assertTrue(math.isfinite(v), k)
            self.assertLessEqual(v, truth + 1e-9, k)

    def test_ceiling_cells_below_relaxed_and_truth(self):
        N = 5
        vals = path_cells(lambda t: PI * (1.0 - t), N, KAPPAS_SMALL)
        for k, v in enumerate(vals):
            t1 = (k + 1) / float(N)
            if t1 < 1.0:
                relaxed, _ = L.level_primal(ceiling_law(t1), L.gamma_fn(t1, ANCHOR0), PI)
            else:
                relaxed = PI  # t = 1: all mass at h = 0, Gamma = 1, cost P = pi
            self.assertTrue(math.isfinite(v), k)
            self.assertLessEqual(v, relaxed / N + 1e-6, k)
            t0 = k / float(N)
            truth = (hull_I() * ((1 - t0) ** 2 - (1 - t1) ** 2) / 2.0) + 2.0 * C_SEG * (t1 ** 2 - t0 ** 2)
            self.assertLessEqual(v, truth + 1e-9, k)

    def test_more_kappas_never_lower(self):
        a = path_cells(lambda t: PI * (1.0 - t), 3, [0.0, 1.0])
        b = path_cells(lambda t: PI * (1.0 - t), 3, [-1.0, 0.0, 0.5, 1.0, 2.0])
        for x, y in zip(a, b):
            self.assertGreaterEqual(y, x - 1e-12)

    def test_infeasible_data_give_inf(self):
        # rho_lo = 0.9 forces P >= 2 pi 0.9 > 2 A_hi / rho_lo when A_hi = 0.5: no body has these data
        v = L.cell_bound(0.1, 0.2, 0.4, 0.5, 0.0, 0.1, 0.9, 0.9, 0.0, ANCHOR0, [0.0])
        self.assertEqual(v, float("inf"))


if __name__ == "__main__":
    unittest.main()
