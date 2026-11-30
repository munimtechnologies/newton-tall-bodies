# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for NOTE-ARM11-INRADIUS.md and check_inradius_note.py.

Every numeric threshold below comes from an inequality, never from a hand-guessed value:
- Lemma 3 (flat contact) on random convex polygons in the disk;
- Lemma 1' (chord bound with the centred inradius) on random polyhedral concave functions, whose
  level sets have exactly computable support functions and inradius;
- the ceiling-path relaxed cost lies between the Hoelder value (Jensen) and the true cost of the
  ceiling body (whose own level sets are admissible), and v = Gamma is forced (int Gamma dmu = w).
"""
import math
import random
import unittest

import check_inradius_note as M

PI = math.pi


def convex_hull(pts):
    pts = sorted(set(pts))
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
    return lower[:-1] + upper[:-1]  # counter-clockwise


def polygon_sides(poly):
    """(length, support value h) of each side of a CCW polygon, about the origin."""
    out = []
    n = len(poly)
    for i in range(n):
        ax, ay = poly[i]
        bx, by = poly[(i + 1) % n]
        dx, dy = bx - ax, by - ay
        L = math.hypot(dx, dy)
        if L == 0.0:
            continue
        nx, ny = dy / L, -dx / L  # outward normal for CCW order
        out.append((L, ax * nx + ay * ny))
    return out


class FlatContact(unittest.TestCase):
    def test_random_polygons(self):
        rng = random.Random(20261130)
        checked = 0
        for _ in range(3000):
            k = rng.randint(3, 14)
            pts = []
            for _ in range(k):
                r = math.sqrt(rng.random())
                a = rng.uniform(0.0, 2.0 * PI)
                pts.append((r * math.cos(a), r * math.sin(a)))
            poly = convex_hull(pts)
            if len(poly) < 3:
                continue
            sides = polygon_sides(poly)
            rho = min(h for _, h in sides)
            if rho <= 1e-6:
                continue  # the origin must be an interior point
            P = sum(L for L, _ in sides)
            for j in range(0, 401):
                eta = rho + (1.0 - rho) * j / 400.0
                mass = sum(L for L, h in sides if h <= eta + 1e-12)
                bound = min(P, 2.0 * math.sqrt(max(0.0, eta * eta - rho * rho)))
                self.assertGreaterEqual(mass, bound - 1e-9, (poly, eta))
            checked += 1
        self.assertGreater(checked, 100)


def support(theta, cs, ns):
    """max x.theta over the unit disk intersected with {n_i . x <= c_i}; None if empty."""
    tx, ty = math.cos(theta), math.sin(theta)

    def ok(x, y):
        if x * x + y * y > 1.0 + 1e-12:
            return False
        return all(nx * x + ny * y <= c + 1e-12 for c, (nx, ny) in zip(cs, ns))

    cands = [(tx, ty)]
    for c, (nx, ny) in zip(cs, ns):
        if abs(c) <= 1.0:
            d = math.sqrt(max(0.0, 1.0 - c * c))
            cands.append((c * nx - d * ny, c * ny + d * nx))
            cands.append((c * nx + d * ny, c * ny - d * nx))
    for i in range(len(cs)):
        for j in range(i + 1, len(cs)):
            (ax, ay), (bx, by) = ns[i], ns[j]
            det = ax * by - ay * bx
            if abs(det) > 1e-14:
                x = (cs[i] * by - cs[j] * ay) / det
                y = (ax * cs[j] - bx * cs[i]) / det
                cands.append((x, y))
    best = None
    for x, y in cands:
        if ok(x, y):
            val = x * tx + y * ty
            best = val if best is None else max(best, val)
    return best


class ChordWithInradius(unittest.TestCase):
    """u(x) = min_i beta_i (1 - n_i . x): concave, 0 <= u on the disk, u > 0 inside.
    K_t = disk ∩ {n_i . x <= 1 - t / beta_i}; its inradius about 0 is min(1, min_i (1 - t/beta_i))."""

    def test_random_polyhedral(self):
        rng = random.Random(1687)
        checked = 0
        for _ in range(40):
            k = rng.randint(2, 6)
            ns, betas = [], []
            for _ in range(k):
                a = rng.uniform(0.0, 2.0 * PI)
                ns.append((math.cos(a), math.sin(a)))
                betas.append(rng.uniform(0.5, 2.0))
            tmax = 0.95 * min(1.0, min(betas))

            def cs_at(t):
                return [1.0 - t / b for b in betas]

            def rho(t):
                return min(1.0, min(cs_at(t)))

            delta = 1e-5
            tgrid = [tmax * (i + 1) / 10.0 for i in range(10)]
            thetas = [2.0 * PI * j / 120.0 for j in range(120)]
            for t in tgrid:
                cs_t, cs_d = cs_at(t), cs_at(t - delta)
                for th in thetas:
                    h_t = support(th, cs_t, ns)
                    h_d = support(th, cs_d, ns)
                    self.assertIsNotNone(h_t)
                    lhs = (h_d - h_t) / delta  # chord slope over [t - delta, t], <= v(theta, t)
                    for i in range(8):
                        s = (t - delta) * i / 8.0
                        rhs = (rho(s) - h_t) / (t - s)
                        self.assertGreaterEqual(lhs, rhs - 1e-6, (t, th, s))
                        checked += 1
                # the inradius is never above any support value
                self.assertLessEqual(rho(t), min(support(th, cs_t, ns) for th in thetas) + 1e-12)
        self.assertGreater(checked, 1000)


class CeilingPath(unittest.TestCase):
    def test_mean_closed_form(self):
        for t in (0.1, 0.5, 0.9):
            rho, P, twoA, w = M.ceiling_level(t)
            U = M.solve_U(rho, P, twoA)
            self.assertIsNotNone(U)
            self.assertAlmostEqual(M.mean_sum(U, rho, P) / twoA, 1.0, places=9)
            direct = M.simpson(lambda u: rho * math.cosh(u) * 2.0 * rho * math.cosh(u), 0.0, U, 4000) \
                + rho * math.cosh(U) * (P - 2.0 * rho * math.sinh(U))
            self.assertAlmostEqual(direct / twoA, 1.0, places=8)

    def test_between_hoelder_and_true(self):
        for k in range(1, 40):
            t = k / 40.0
            val, info = M.relaxed_cost(t)
            self.assertGreaterEqual(val, M.holder_cost(t) * (1.0 - 1e-9), t)   # Jensen
            self.assertLessEqual(val, M.hull_true_cost(t) * (1.0 + 1e-9), t)    # ceiling body is admissible
            self.assertAlmostEqual(info["gamma_int"] / info["w"], 1.0, places=7)  # v = Gamma forced
            self.assertAlmostEqual(info["mass"] / info["P"], 1.0, places=12)
            self.assertAlmostEqual(info["mean_h"] / info["r"], 1.0, places=7)

    def test_reference_totals(self):
        self.assertAlmostEqual(M.integrate_midpoint(M.holder_cost, 2000), PI / 2.0, places=5)
        self.assertAlmostEqual(M.integrate_midpoint(M.hull_true_cost, 2000), 7.0 * PI ** 3 / 96.0, places=9)


if __name__ == "__main__":
    unittest.main()
