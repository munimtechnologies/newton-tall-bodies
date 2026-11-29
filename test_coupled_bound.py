# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for coupled_bound.py (arm 10, COUPLED-BOUND.md, gate C0)."""
import math
import random
import unittest

import numpy as np

import coupled_bound as cb

PI = math.pi


def brute_dp(N, M, U_of_grid, coupling=True, constraints=True):
    """Full O(N M^2) reference DP with the scalar edge functions and no band."""
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U_of_grid(a), dtype=float)
    t = cb.time_grid(N)
    V = [math.inf] * (M + 1)
    V[M] = 0.0
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        W = [math.inf] * (M + 1)
        for k in range(M + 1):
            best = math.inf
            for j in range(k, M + 1):
                if V[j] == math.inf:
                    continue
                if not cb.edge_feasible(t0, t1, a[j], am1[j], a[k], am1[k], constraints):
                    continue
                c = V[j] + cb.edge_cost(t0, t1, a[j], am1[j], a[k], U[j], coupling)
                if c < best:
                    best = c
            W[k] = best
        V = W
    return V[0]


def disk_poly(n):
    return [(math.cos(2 * PI * k / n), math.sin(2 * PI * k / n)) for k in range(n)]


def clip(poly, gx, gy, c):
    """Part of a convex polygon where gx*x + gy*y >= c."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp = gx * p[0] + gy * p[1] - c
        fq = gx * q[0] + gy * q[1] - c
        if fp >= 0:
            out.append(p)
        if (fp >= 0) != (fq >= 0):
            s = fp / (fp - fq)
            out.append((p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])))
    return out


def area_perim(poly):
    if len(poly) < 3:
        return 0.0, 0.0
    A = P = 0.0
    for i in range(len(poly)):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % len(poly)]
        A += x0 * y1 - x1 * y0
        P += math.hypot(x1 - x0, y1 - y0)
    return abs(A) / 2, P


def level_set(planes, t, base):
    poly = base
    for alpha, gx, gy in planes:
        poly = clip(poly, gx, gy, t - alpha)
        if len(poly) < 3:
            return []
    return poly


class Integrand(unittest.TestCase):
    def test_convex_and_monotone(self):
        rng = random.Random(1)
        for _ in range(3000):
            t = rng.uniform(0.01, 1.0)
            a = rng.uniform(0.0, PI)
            U = float(cb.u_elem(a))
            w1, w2 = sorted((rng.uniform(0, 12), rng.uniform(0, 12)))
            f = lambda w: cb.lam(t, a, w, U)
            self.assertLessEqual(f(0.5 * (w1 + w2)), 0.5 * (f(w1) + f(w2)) + 1e-12)
            self.assertLessEqual(f(w1), f(w2) + 1e-12)
            # nonincreasing in t and in a (U nondecreasing in a)
            t2 = min(1.0, t + rng.uniform(0, 0.3))
            self.assertGreaterEqual(f(w2) + 1e-12, cb.lam(t2, a, w2, U))
            a2 = min(PI, a + rng.uniform(0, 0.5))
            self.assertGreaterEqual(f(w2) + 1e-12, cb.lam(t, a2, w2, float(cb.u_elem(a2))))

    def test_cone_integrand_is_exact(self):
        # cone u = 1 - |x|: A = pi(1-t)^2, -A' = 2 pi (1-t) = P = t(-A') + 2A
        for t in np.linspace(0.01, 0.99, 50):
            A, w = PI * (1 - t) ** 2, 2 * PI * (1 - t)
            self.assertAlmostEqual(t * w + 2 * A, 2 * PI * (1 - t), places=12)
            self.assertAlmostEqual(cb.lam(t, A, w, float(cb.u_elem(A))), 2 * PI * (1 - t), places=9)


class Perimeter(unittest.TestCase):
    def test_pmax_upper_dominates_family_points(self):
        rng = random.Random(2)
        for _ in range(400):
            m = rng.randint(3, 300)
            th = rng.uniform(0, 2 * PI / m)
            a, P = cb.family(m, th)
            if a <= 0:
                continue
            self.assertGreaterEqual(cb.pmax_upper(a), P * (1 - 1e-12))
            self.assertLessEqual(cb.pmax_upper(a), float(cb.u_elem(a)) * (1 + 1e-9))

    def test_pmax_upper_dominates_inscribed_polygons(self):
        rng = random.Random(3)
        for _ in range(1500):
            k = rng.randint(3, 9)
            pts = [(math.cos(x), math.sin(x)) for x in sorted(rng.uniform(0, 2 * PI) for _ in range(k))]
            A, P = area_perim(pts)
            if A <= 1e-9:
                continue
            self.assertLessEqual(P, cb.pmax_upper(A) + 1e-9)

    def test_pmax_upper_monotone_and_limits(self):
        a = cb.area_grid(400)
        u = cb.u_bogosel(a)
        self.assertTrue(np.all(np.diff(u) >= -1e-12))
        self.assertAlmostEqual(cb.pmax_upper(1e-9), 4.0, places=6)
        self.assertAlmostEqual(cb.pmax_upper(PI), 2 * PI, places=9)
        # small-area expansion Pmax(a) = 4 + a - a^2/8 + O(a^3) (LOWER-BOUND.md)
        for x in (1e-3, 1e-2):
            self.assertAlmostEqual(cb.pmax_upper(x), 4 + x - x * x / 8, delta=5 * x ** 3 + 1e-10)


class MinkowskiLemma(unittest.TestCase):
    def test_level_sets_of_random_concave_functions(self):
        """A(s) >= (1-l)^2 pi + l(1-l) P(t) + l^2 A(t) for s = l t (finite form of the lemma)."""
        rng = random.Random(4)
        base = disk_poly(2048)
        checked = 0
        for _ in range(12):
            planes = []
            for _ in range(rng.randint(2, 5)):
                R = rng.uniform(0.3, 2.5)
                ph = rng.uniform(0, 2 * PI)
                planes.append((R + rng.uniform(0.0, 0.6), R * math.cos(ph), R * math.sin(ph)))
            samples = [(r * math.cos(p), r * math.sin(p)) for r, p in
                       ((math.sqrt(rng.random()), rng.uniform(0, 2 * PI)) for _ in range(3000))]
            umax = max(min(al + gx * x + gy * y for al, gx, gy in planes) for x, y in samples)
            for frac in (0.3, 0.6, 0.9):
                t = frac * umax
                At, Pt = area_perim(level_set(planes, t, base))
                if At <= 0:
                    continue
                for lam_ in (0.3, 0.7, 0.97):
                    As, _ = area_perim(level_set(planes, lam_ * t, base))
                    rhs = (1 - lam_) ** 2 * PI + lam_ * (1 - lam_) * Pt + lam_ ** 2 * At
                    self.assertGreaterEqual(As + 1e-5, rhs)
                    checked += 1
        self.assertGreater(checked, 40)


class DynamicProgramme(unittest.TestCase):
    def test_band_matches_brute_force(self):
        for kind in ("elem", "bogosel"):
            for cpl, con in ((True, True), (False, False), (True, False), (False, True)):
                N, M = 6, 40
                ref = min(brute_dp(N, M, cb.U_KINDS[kind], cpl, con), cb.CAP)
                got = cb.dp(N, M, cb.U_KINDS[kind], cpl, con)["dp_value"]
                self.assertAlmostEqual(got, ref, delta=1e-12 * max(1.0, ref), msg=f"{kind} {cpl} {con}")

    def test_cone_and_radial_paths_feasible_and_below_true_value(self):
        for kind in ("elem", "bogosel"):
            for prof, val in ((cb.cone_area, PI), (cb.radial_area, 27 * PI / 32)):
                pc = cb.path_cost(60, 3000, cb.U_KINDS[kind], prof)
                self.assertTrue(pc["feasible"], pc)
                self.assertEqual(pc["start_index"], 3000)
                self.assertEqual(pc["end_index"], 0)
                self.assertLessEqual(pc["cost"], val + 1e-9)
                self.assertGreater(pc["cost"], 0.6 * val)
        r = cb.dp(60, 3000, cb.u_elem)
        self.assertLessEqual(r["dp_value"], cb.path_cost(60, 3000, cb.u_elem, cb.cone_area)["cost"] + 1e-12)
        self.assertLessEqual(r["dp_value"], cb.path_cost(60, 3000, cb.u_elem, cb.radial_area)["cost"] + 1e-12)

    def test_uncoupled_reproduces_corollary_1_from_below(self):
        r = cb.dp(40, 4000, cb.u_elem, coupling=False, constraints=False, keep_path=True)
        closed = cb.elementary_closed_form()
        self.assertAlmostEqual(closed, 0.92449, delta=1e-5)
        self.assertLessEqual(r["dp_value"], closed + 1e-12)
        self.assertGreater(r["dp_value"], 0.78)
        self.assertFalse(r["hit_cap"])
        self.assertEqual(r["path_a"][0], cb.A_TOP)
        self.assertEqual(r["path_a"][-1], 0.0)
        self.assertTrue(all(x >= y for x, y in zip(r["path_a"], r["path_a"][1:])))

    def test_refinement_and_ordering(self):
        coarse = cb.dp(20, 1000, cb.u_elem)["dp_value"]
        unc = cb.dp(20, 1000, cb.u_elem, coupling=False, constraints=False)["dp_value"]
        self.assertGreaterEqual(coarse + 1e-12, unc)        # more constraints never lower the minimum
        self.assertLess(coarse, cb.RECORD_HI)
        bog = cb.dp(20, 1000, cb.u_bogosel)["dp_value"]
        self.assertGreaterEqual(bog + 1e-12, coarse)        # U_bogosel <= U_elem pointwise

    def test_grids(self):
        a = cb.area_grid(10)
        self.assertGreater(a[-1], PI)
        self.assertLess(a[-2], PI)
        self.assertEqual(a[0], 0.0)
        t = cb.time_grid(7)
        self.assertEqual(t[0], 0.0)
        self.assertEqual(t[-1], 1.0)

    def test_band_width_cap_argument(self):
        for N, M in ((20, 1000), (100, 8000), (200, 16000)):
            dt, h = 1.0 / N, cb.A_TOP / M
            B = cb.band_width(dt, h, M)
            if B >= M:
                continue
            drop = B * h                    # smallest drop lower bound outside the band: (d-1) h >= B h
            w = drop / dt
            self.assertGreaterEqual(dt * w ** 3 / (2 * PI * cb.UP) ** 2, cb.CAP)


if __name__ == "__main__":
    unittest.main()
