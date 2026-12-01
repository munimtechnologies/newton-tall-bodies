#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for NOTE-ALLBODIES-HALF.md and check_allbodies_half.py. No hand-guessed thresholds: Lemma H is tested as
the proved inequality it is, the split against the unsplit quadrature, and the Hoelder halves against the
midpoint-rule error bound (b - a) step^2 max|f''| / 24."""
import math
import random
import unittest

import check_allbodies_half as H
import check_inradius_note as C


def random_body(rnd, e):
    """u = min(1, min_i l_i) with l_i(x) = 1 + s_i <d_i, x - x0>, every l_i >= 0 on the unit disk, |x0| = e.
    Concave, 0 <= u <= 1 on the disk, u(x0) = 1."""
    phi = rnd.uniform(0.0, 2.0 * math.pi)
    x0 = (e * math.cos(phi), e * math.sin(phi))
    planes = []
    for _ in range(rnd.randrange(1, 9)):
        a = rnd.uniform(0.0, 2.0 * math.pi)
        d = (math.cos(a), math.sin(a))
        s = rnd.uniform(0.0, 1.0) / (1.0 + d[0] * x0[0] + d[1] * x0[1])   # min over the disk is 1 - s(1 + <d, x0>)
        planes.append((s, d))

    def u(x, y):
        val = 1.0
        for s, d in planes:
            val = min(val, 1.0 + s * (d[0] * (x - x0[0]) + d[1] * (y - x0[1])))
        return val
    return u, x0


class TestLemmaH(unittest.TestCase):
    def test_bodies_are_admissible(self):
        rnd = random.Random(11)
        for _ in range(100):
            e = rnd.uniform(0.0, 0.999)
            u, x0 = random_body(rnd, e)
            self.assertEqual(u(*x0), 1.0)
            for k in range(64):
                a = 2.0 * math.pi * k / 64.0
                self.assertGreaterEqual(u(math.cos(a), math.sin(a)), -1e-12)

    def test_centre_height_and_centred_disk(self):
        """u(0) >= 1/(1 + e), and u >= t on the circle of radius 1 - (1 + e) t about the centre."""
        rnd = random.Random(5)
        for _ in range(300):
            e = rnd.uniform(0.0, 0.999)
            u, _x0 = random_body(rnd, e)
            self.assertGreaterEqual(u(0.0, 0.0), 1.0 / (1.0 + e) - 1e-12)
            for j in range(1, 20):
                t = j / 20.0 / (1.0 + e)
                r = (1.0 - (1.0 + e) * t) * (1.0 - 1e-9)
                for k in range(48):
                    a = 2.0 * math.pi * k / 48.0
                    self.assertGreaterEqual(u(r * math.cos(a), r * math.sin(a)), t - 1e-12)


class TestSplit(unittest.TestCase):
    def test_split_equals_unsplit_quadrature(self):
        n, sn = 20, 200
        lo, up = H.split(n, simpson_n=sn)
        full = C.integrate_midpoint(lambda t: C.relaxed_cost(t, sn)[0], 2 * n)
        self.assertLessEqual(abs(lo + up - full), 1e-12 * abs(full))

    def test_hoelder_halves(self):
        n = 400
        bound = 0.5 * (0.5 / n) ** 2 * (6.0 * math.pi) / 24.0      # |f''| = 6 pi/(2 - t)^4 <= 6 pi on [0, 1]
        self.assertLessEqual(abs(H.mid_int(C.holder_cost, 0.0, 0.5, n) - math.pi / 6.0), bound)
        self.assertLessEqual(abs(H.mid_int(C.holder_cost, 0.5, 1.0, n) - math.pi / 3.0), bound)

    def test_gain_nonnegative_on_sample_levels(self):
        """Lemma 3 only adds constraints, so C_t >= the Hoelder cost at every level."""
        for t in (0.05, 0.25, 0.45, 0.55, 0.75, 0.95):
            self.assertGreaterEqual(H.relaxed(t), C.holder_cost(t) * (1.0 - 1e-9))


if __name__ == "__main__":
    unittest.main()
