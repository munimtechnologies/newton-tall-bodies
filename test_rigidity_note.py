# Copyright 2026 MV2, Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
"""Numerical checks of NOTE-ARM11-RIGIDITY.md (standard library only).

Made with AI agents working in MV2's name; no human has checked it.
Run: python -m unittest -v test_rigidity_note
"""
import math
import random
import unittest

PI = math.pi


def quad(f, a, b, n=20000):
    """Composite Simpson rule (n even)."""
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3


def hull_segment_J(l):
    """Support-function form for the hull of the unit disk and the centred segment
    [-l, l] x {0} at height 1: J = (1/2) int (1 - l|cos|)^3 dtheta + (1/2) * 2 * (2l) * 1."""
    side = 0.5 * quad(lambda th: (1 - l * abs(math.cos(th))) ** 3, 0.0, 2 * PI)
    top = 0.5 * (2 * (2 * l)) * 1.0  # two atoms of mass 2l at theta = +-pi/2, where v = 1
    return side + top


def closed_form_J(l):
    return PI - 4 * l + 1.5 * PI * l * l - (4.0 / 3.0) * l ** 3


class TestNote(unittest.TestCase):
    def test_cone(self):
        self.assertAlmostEqual(hull_segment_J(0.0), PI, places=9)

    def test_closed_form(self):
        for l in (0.1, 0.3, 0.5552, PI / 4, 0.9):
            self.assertAlmostEqual(hull_segment_J(l), closed_form_J(l), places=8)

    def test_ceiling_path_body(self):
        l = PI / 4
        self.assertAlmostEqual(closed_form_J(l), 7 * PI ** 3 / 96, places=12)
        self.assertAlmostEqual(7 * PI ** 3 / 96, 2.260874, places=6)
        for t in (0.0, 0.2, 0.5, 0.8, 1.0):
            A = PI * (1 - t) ** 2 + 4 * l * t * (1 - t)
            P = 2 * PI * (1 - t) + 4 * l * t
            self.assertAlmostEqual(A, PI * (1 - t), places=12)
            self.assertAlmostEqual(P, PI * (2 - t), places=12)
            # (4c) with equality: P = t(-A') + 2A, with -A' = pi
            self.assertAlmostEqual(P, t * PI + 2 * A, places=12)
        level_bound = quad(lambda t: PI / (2 - t) ** 2, 0.0, 1.0)
        self.assertAlmostEqual(level_bound, PI / 2, places=10)
        I = 2 * (hull_segment_J(l) - 2 * l)
        self.assertAlmostEqual(I, 7 * PI ** 3 / 48 - PI, places=8)
        # per-level true cost (1-t) I + t pi integrates to J
        self.assertAlmostEqual(quad(lambda t: (1 - t) * I + t * PI, 0, 1), closed_form_J(l), places=8)
        self.assertAlmostEqual(I / (PI / 4), 1.7573, places=3)

    def test_screwdriver_minimum(self):
        l_star = (3 * PI - math.sqrt(9 * PI ** 2 - 64)) / 8
        self.assertAlmostEqual(l_star, 0.5553, places=3)
        self.assertAlmostEqual(closed_form_J(l_star), 2.14518, places=4)
        d = 4 - 3 * PI * l_star + 4 * l_star ** 2  # -dJ/dl
        self.assertAlmostEqual(d, 0.0, places=12)

    def test_radial_optimum(self):
        # |u'| = (4/3) r^(1/3): total drop 1, J = 2 pi int r / u'^2 = 27 pi / 32
        drop = quad(lambda r: (4.0 / 3.0) * r ** (1.0 / 3.0), 0.0, 1.0)
        # r^(1/3) is not smooth at 0, so Simpson converges only like h^(4/3): loose tolerance
        self.assertAlmostEqual(drop, 1.0, places=4)
        J = 2 * PI * quad(lambda r: r / ((4.0 / 3.0) ** 2 * r ** (2.0 / 3.0)), 0.0, 1.0)
        self.assertAlmostEqual(J, 27 * PI / 32, places=4)
        self.assertGreater(27 * PI / 32, 2.13980345235297630)

    def test_one_scale_bound(self):
        # 2 pi int_1^inf R^-3 (1 - 1/R)^2 dR = 2 pi int_0^1 s (1 - s)^2 ds = pi / 6
        val = 2 * PI * quad(lambda s: s * (1 - s) ** 2, 0.0, 1.0)
        self.assertAlmostEqual(val, PI / 6, places=12)

    def test_hoelder_remainder(self):
        rng = random.Random(20261129)
        for _ in range(2000):
            n = rng.randint(1, 8)
            v = [rng.random() * rng.choice((0.1, 1, 5)) for _ in range(n)]
            w = [rng.random() + 1e-9 for _ in range(n)]
            W = sum(w)
            p = [x / W for x in w]
            m = sum(pi * vi for pi, vi in zip(p, v))
            var = sum(pi * (vi - m) ** 2 for pi, vi in zip(p, v))
            e3 = sum(pi * vi ** 3 for pi, vi in zip(p, v))
            self.assertGreaterEqual(e3 + 1e-12, m ** 3 + 2 * m * var)

    def test_gap_chord(self):
        # chord of end values a, b >= m on a gap of width alpha < pi is >= m everywhere,
        # and its integral is (a + b) tan(alpha / 2)
        rng = random.Random(7)
        for _ in range(500):
            alpha = rng.uniform(0.01, PI - 0.01)
            m = rng.uniform(0.0, 2.0)
            a = m + rng.uniform(0.0, 1.0)
            b = m + rng.uniform(0.0, 1.0)

            def chord(x):
                return (a * math.sin(alpha - x) + b * math.sin(x)) / math.sin(alpha)

            for k in range(11):
                self.assertGreaterEqual(chord(alpha * k / 10) + 1e-12, m)
            integral = quad(chord, 0.0, alpha, 2000)
            self.assertAlmostEqual(integral, (a + b) * math.tan(alpha / 2), places=7)
            self.assertLessEqual(alpha, 2 * math.tan(alpha / 2) + 1e-15)


if __name__ == "__main__":
    unittest.main()
