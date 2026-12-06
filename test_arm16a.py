# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Tests for arm 16a (PREREG-ARM16A.md, gate Q0): Lemmas M1-M3 on random convex polygons in the unit disk, the
closed form and monotonicity of the Lemma M4 charge, Lemma M5, and the adversary DP against brute force."""
import itertools
import math
import random
import unittest

import numpy as np

import arm16a_moment_path as M
import arm13p_path as P13

PI = math.pi
GLX, GLW = np.polynomial.legendre.leggauss(3)


def trap(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2.0)


# ------------------------------------------------------------------------------------------------ polygons
def hull(points):
    pts = sorted(set(points))
    if len(pts) < 3:
        return pts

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
    return lower[:-1] + upper[:-1]          # counter-clockwise


def poly_data(poly):
    """A, P, J0 (about the origin), K = int |x|^2 dS, R = int (|x|^2 - K/P)^2 dS (exact for polygons)."""
    A = P = J0 = K = G2 = 0.0
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        cr = x0 * y1 - x1 * y0
        A += 0.5 * cr
        J0 += cr * (x0 * x0 + x0 * x1 + x1 * x1 + y0 * y0 + y0 * y1 + y1 * y1) / 12.0
        ell = math.hypot(x1 - x0, y1 - y0)
        P += ell
        K += ell * (x0 * x0 + y0 * y0 + x0 * x1 + y0 * y1 + x1 * x1 + y1 * y1) / 3.0
        for s, wt in zip(GLX, GLW):
            u = 0.5 * (s + 1.0)
            x, y = x0 + u * (x1 - x0), y0 + u * (y1 - y0)
            G2 += 0.5 * wt * ell * (x * x + y * y) ** 2
    return A, P, J0, K, G2 - K * K / P


def random_polygons(seed=16, count=400):
    rng = random.Random(seed)
    out = []

    def in_disk(cx, cy, r):
        while True:
            x, y = rng.uniform(-1, 1), rng.uniform(-1, 1)
            if x * x + y * y <= 1.0:
                return cx + r * x, cy + r * y
    for k in range(count):
        kind = k % 5
        m = rng.randint(3, 40)
        if kind == 0:                                   # anywhere in the disk
            pts = [in_disk(0.0, 0.0, 1.0) for _ in range(m)]
        elif kind == 1:                                 # small, off centre (origin outside)
            ang = rng.uniform(0, 2 * PI)
            pts = [in_disk(0.7 * math.cos(ang), 0.7 * math.sin(ang), 0.2) for _ in range(m)]
        elif kind == 2:                                 # thin, around a chord
            a, b = in_disk(0, 0, 0.99), in_disk(0, 0, 0.99)
            nx, ny = -(b[1] - a[1]), b[0] - a[0]
            nn = math.hypot(nx, ny) or 1.0
            pts = []
            for _ in range(m):
                s, e = rng.random(), rng.uniform(-1e-3, 1e-3)
                pts.append((a[0] + s * (b[0] - a[0]) + e * nx / nn, a[1] + s * (b[1] - a[1]) + e * ny / nn))
        elif kind == 3:                                 # inscribed in the unit circle
            pts = [(math.cos(t), math.sin(t)) for t in (rng.uniform(0, 2 * PI) for _ in range(m))]
        else:                                           # centred near-disks of random radius
            r = rng.uniform(0.05, 1.0)
            pts = [(r * math.cos(2 * PI * i / m), r * math.sin(2 * PI * i / m)) for i in range(max(m, 12))]
        poly = hull(pts)
        if len(poly) >= 3 and abs(poly_data(poly)[0]) > 1e-9:
            out.append(poly)
    return out


class TestLemmasOnPolygons(unittest.TestCase):
    def test_m1_m2_m3(self):
        polys = random_polygons()
        self.assertGreater(len(polys), 300)
        worst = {}
        for poly in polys:
            A, P, J0, K, R = poly_data(poly)
            tol = 1e-11
            self.assertGreaterEqual(K, 4.0 * J0 - tol)                      # M1
            self.assertGreaterEqual(P * K, 4.0 * A * A - tol)               # M1
            self.assertLessEqual(K, P + tol)                                # M1
            self.assertGreaterEqual(P, 4.0 * J0 - tol)                      # M1 consequence
            self.assertLessEqual(R, K * (P - K) / P + tol)                  # M2
            self.assertGreaterEqual(J0, A * P * P / 192.0 - tol)            # M3
            self.assertGreaterEqual(J0, A * A / (2 * PI) - tol)             # classical
            self.assertLessEqual(J0, A - A * A / (2 * PI) + tol)            # classical
            worst["m3"] = min(worst.get("m3", 9.0), J0 / (A * P * P / 192.0))
        self.assertGreaterEqual(worst["m3"], 1.0)

    def test_unit_disk_equalities(self):
        m = 4096
        poly = [(math.cos(2 * PI * i / m), math.sin(2 * PI * i / m)) for i in range(m)]
        A, P, J0, K, R = poly_data(poly)
        self.assertAlmostEqual(K, 4 * J0, delta=1e-5)
        self.assertAlmostEqual(P * K, 4 * A * A, delta=1e-4)
        self.assertAlmostEqual(J0, PI / 2, delta=1e-5)

    def test_tent_variance(self):
        L = 1.7
        for c in (0.0, 0.3, 0.85, 1.2, 1.7):
            s = np.linspace(0.0, L, 200001)
            f = np.where(s <= c, s / c if c > 0 else 1.0, (L - s) / (L - c) if c < L else 1.0)
            if c == 0.0:
                f = (L - s) / L
            if c == L:
                f = s / L
            f = f / trap(f, s)
            mu = trap(s * f, s)
            var = trap((s - mu) ** 2 * f, s)
            self.assertAlmostEqual(var, (L * L - c * L + c * c) / 18.0, delta=1e-6)
            self.assertGreaterEqual(var, L * L / 24.0 - 1e-6)


# ------------------------------------------------------------------------------------------------ charge
def brute_charge(w, a, A, J, P, n=400000):
    u_lo = max(4 * J / P, 4 * A * A / P ** 2)
    u = np.linspace(u_lo, 1.0, n + 2)[:-1]
    u = u[u > 0]
    vals = w ** 3 / P ** 2 + 2 * w * (w * u - a) ** 2 / (P ** 2 * u * (1 - u))
    return float(vals.min())


class TestCharge(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(7)

    def sample(self):
        r = self.rng
        A = r.uniform(0.05, PI)
        P = r.uniform(max(2 * A, 2 * math.sqrt(PI * A)), 2 * PI + 1.0)
        J = r.uniform(max(A * A / (2 * PI), A * P * P / 192.0), min(A - A * A / (2 * PI), P / 4.0) + 1e-15)
        w = r.uniform(0.1, 5.0)
        a = r.uniform(0.0, w)
        return w, a, A, J, P

    def test_closed_form_vs_brute(self):
        done = 0
        for _ in range(400):
            w, a, A, J, P = self.sample()
            if not (A * A / (2 * PI) <= J <= min(A - A * A / (2 * PI), P / 4.0)):
                continue
            g = float(M.cell_charge(w, A, P, np.array([J]), np.array([a]))[0])   # Pb = P (cap not binding)
            b = brute_charge(w, a, A, J, P)
            self.assertLessEqual(g, b + 1e-9 * (1 + b))
            self.assertGreaterEqual(g, b - 2e-3 * (1 + b))
            done += 1
        self.assertGreater(done, 100)

    def test_monotone_in_P(self):
        done = 0
        for _ in range(400):
            w, a, A, J, P = self.sample()
            P2 = P * self.rng.uniform(1.0, 1.5)
            if not (A * A / (2 * PI) <= J <= min(A - A * A / (2 * PI), P / 4.0)) or A * P2 * P2 / 192.0 > J:
                continue
            g1 = float(M.cell_charge(w, A, P, np.array([J]), np.array([a]))[0])
            g2 = float(M.cell_charge(w, A, P2, np.array([J]), np.array([a]))[0])
            self.assertGreaterEqual(g1, g2 - 1e-12 * (1 + g1))
            done += 1
        self.assertGreater(done, 50)

    def test_cap_binds(self):
        w, a, A = 2.0, 0.5, 0.3
        J = A * A / (2 * PI)
        Pc = 5.0
        cap = math.sqrt(192.0 * J / A)
        self.assertLess(cap, Pc)
        g = float(M.cell_charge(w, A, Pc, np.array([J]), np.array([a]))[0])
        self.assertGreaterEqual(g, w ** 3 / cap ** 2 - 1e-12)

    def test_infeasible_when_4J_above_P(self):
        g = M.cell_charge(1.0, 1.0, 1.0, np.array([0.3]), np.array([0.5]))
        self.assertTrue(np.isinf(g[0]))

    def test_m5_disk_path_has_no_moment_term(self):
        rng = random.Random(3)
        for _ in range(300):
            A = rng.uniform(0.01, PI)
            Pc = rng.uniform(max(2 * A, 2 * math.sqrt(PI * A)), 2 * PI)
            w = rng.uniform(0.1, 5.0)
            J = A * A / (2 * PI)
            a = A * w / PI
            g = float(M.cell_charge(w, A, Pc, np.array([J]), np.array([a]))[0])
            Pb = min(Pc, math.sqrt(192.0 * J / A))
            self.assertAlmostEqual(g, w ** 3 / Pb ** 2, delta=1e-12 * (1 + g))


# ------------------------------------------------------------------------------------------------ DP
def brute_dp(cells, n, NJ):
    dd = (PI / 4.0) / (NJ - 1)
    grid = [dd * i for i in range(NJ)]
    best = float("inf")
    for seq in itertools.product(range(NJ), repeat=len(cells)):
        deltas = [0.0] + [grid[i] for i in seq]
        tot, ok = 0.0, True
        for m, (tm, Am, w, Pc, base, Aa, Ab) in enumerate(cells):
            if deltas[m + 1] > Ab - Ab * Ab / PI + 1e-12:
                ok = False
                break
            Ja, Jb = M.jdisk(Aa) + deltas[m], M.jdisk(Ab) + deltas[m + 1]
            a = (Ja - Jb) * n
            step = n * dd
            if a < -1e-9 * step or a > w + 1e-9 * step:
                ok = False
                break
            tot += float(M.cell_charge(w, Am, Pc, np.array([0.5 * (Ja + Jb)]), np.array([a]))[0]) / n
        if ok:
            best = min(best, tot)
    return best


class TestDP(unittest.TestCase):
    def test_dp_matches_brute_force(self):
        for A_fn in (lambda t: PI * (1 - t) ** 1.5, lambda t: PI * (1 - 0.8 * t), lambda t: PI * (1 - t) ** 2):
            n, NJ = 3, 9
            cells = M.path_cells(A_fn, n)
            dp, deltas, relaxed = M.adversary_dp(cells, n, NJ)
            b = brute_dp(cells, n, NJ)
            if math.isinf(b):
                self.assertTrue(math.isinf(dp))
            else:
                self.assertAlmostEqual(dp, b, delta=1e-12 * (1 + b))
                self.assertEqual(len(deltas), n + 1)
                self.assertEqual(deltas[0], 0.0)

    def test_dp_never_worse_than_disk_path(self):
        for A_fn in (lambda t: PI * (1 - t) ** 1.3, P13.ceiling_A, P13.cone_A):
            n = 20
            cells = M.path_cells(A_fn, n)
            dp, _, _ = M.adversary_dp(cells, n, 201)
            self.assertLessEqual(dp, M.disk_path_total(cells, n) + 1e-12)
            self.assertGreaterEqual(dp, M.baseline(cells) - 1e-12)

    def test_baseline_is_arm13p_continuum(self):
        for A_fn in (P13.ceiling_A, P13.cone_A):
            for n in (10, 40):
                self.assertAlmostEqual(M.baseline(M.path_cells(A_fn, n)), P13.continuum_2d(A_fn, n), delta=1e-13)

    def test_cone_gain_zero(self):
        r = M.run_one(P13.cone_A, 40, 401)
        self.assertLessEqual(abs(r["gain_dp"]), 1e-4)      # O(h^4) time-discretisation residue (desk estimate)
        self.assertAlmostEqual(r["base"], PI, delta=0.01)


if __name__ == "__main__":
    unittest.main()
