# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Gate K0 of arm 14 (PREREG-ARM14.md): the measuring code against bodies with known answers."""
import math
import os
import random
import unittest

import numpy as np

import gap_anatomy as g

PI = math.pi


class TestImages(unittest.TestCase):
    def test_axis_and_generic_counts(self):
        self.assertEqual(len(g.images_d2([(0.5, 0.0, 1.0)])), 2)
        self.assertEqual(len(g.images_d2([(0.5, PI / 2, 1.0)])), 2)
        self.assertEqual(len(g.images_d2([(0.5, 0.7, 0.4)])), 4)

    def test_images_are_d2_symmetric(self):
        pts = g.images_d2([(0.6, 0.7, 0.4)])
        got = sorted((round(x, 9), round(y, 9)) for x, y, _ in pts)
        x, y = 0.6 * math.cos(0.7), 0.6 * math.sin(0.7)
        want = sorted((round(a, 9), round(b, 9)) for a in (x, -x) for b in (y, -y))
        self.assertEqual(got, want)

    @unittest.skipUnless(os.path.exists(g.BODY_PATH), "record body file not present")
    def test_record_has_150_images(self):
        pts, _ = g.load_record()
        self.assertEqual(len(pts), 150)
        self.assertAlmostEqual(float(pts[:, 2].max()), 1.0, places=12)


class TestHull(unittest.TestCase):
    def test_upper_hull(self):
        self.assertEqual(g.upper_hull([0, 1, 2], [0, 1, 0]), [0, 1, 2])
        self.assertEqual(g.upper_hull([0, 1, 2], [0, -1, 0]), [0, 2])
        self.assertEqual(g.upper_hull([0, 1, 2], [0, 1, 2]), [0, 2])


class TestKnownBodies(unittest.TestCase):
    K, NT = 2048, 400

    def test_cone(self):
        res, _ = g.run_one(g.cone_points(), self.K, self.NT, with_bog=False)
        self.assertAlmostEqual(res["J"], PI, delta=2e-3)
        self.assertAlmostEqual(res["J"] / res["H"], 1.0, delta=1e-9)
        self.assertAlmostEqual(res["area_integral_w"], PI, delta=2e-3)
        self.assertLess(abs(res["max_P_over_cpl"] - 1.0), 1e-4)       # equality for the cone
        self.assertAlmostEqual(res["C_coupling_only"], PI, delta=2e-3)

    def test_offset_apex_exact_values(self):
        a = 0.4
        res, _ = g.run_one(g.apex_points(a), self.K, self.NT, with_bog=False)
        self.assertAlmostEqual(res["J"], PI * (1 + 1.5 * a * a), delta=3e-3)
        self.assertAlmostEqual(res["H"], PI, delta=3e-3)
        self.assertAlmostEqual(res["lemma_2mV"], PI * a * a, delta=3e-3)
        self.assertAlmostEqual(res["lemma_capture"], 2.0 / 3.0, delta=5e-3)

    def test_w_is_minus_area_derivative(self):
        lv = g.level_sets(g.apex_points(0.3), self.K, self.NT)
        A, w, dt = lv["A"], lv["S1"], lv["dt"]
        fd = (A[:-2] - A[2:]) / (2 * dt)
        self.assertLess(float(np.max(np.abs(fd - w[1:-1]))), 2e-3)

    def test_symmetric_two_point_body_chain_order(self):
        pts = g.images_d2([(0.5, 0.0, 1.0), (0.7, 0.9, 0.5)])
        res, _ = g.run_one(pts, self.K, self.NT, with_bog=False)
        self.assertGreaterEqual(res["J"], res["H"] - 1e-9)
        self.assertGreaterEqual(res["H"], res["C_elementary"] - 1e-9)
        self.assertGreaterEqual(res["J_minus_H"] + 1e-9, res["lemma_2mV"] - 1e-6)
        self.assertLessEqual(res["max_P_over_cpl"], 1.0 + 1e-4)
        self.assertAlmostEqual(res["area_integral_w"], PI, delta=3e-3)


class TestPerimeterBound(unittest.TestCase):
    def test_disk_and_tiny_area(self):
        self.assertAlmostEqual(g.pmax_upper(PI), 2 * PI, delta=1e-9)
        self.assertAlmostEqual(g.pmax_upper(1e-6), 4.0, delta=1e-3)

    def test_monotone_and_below_two_pi(self):
        vals = [g.pmax_upper(a) for a in np.linspace(0.01, 3.1, 40)]
        self.assertTrue(all(b >= a - 1e-9 for a, b in zip(vals, vals[1:])))
        self.assertTrue(all(v <= 2 * PI * (1 + 1e-9) for v in vals))

    def test_random_inscribed_polygons_below_bound(self):
        rng = random.Random(14)
        for _ in range(300):
            n = rng.randint(3, 9)
            cuts = sorted(rng.random() for _ in range(n - 1))
            ang = [2 * PI * (b - a) for a, b in zip([0.0] + cuts, cuts + [1.0])]
            area = 0.5 * sum(math.sin(x) for x in ang)
            per = 2 * sum(math.sin(x / 2) for x in ang)
            if area <= 1e-6:
                continue
            self.assertLessEqual(per, g.pmax_upper(area) + 1e-9)


if __name__ == "__main__":
    unittest.main()
