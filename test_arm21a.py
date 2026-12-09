# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name; no human expert has checked it.
"""Unit tests for arm21a.py (run after fetch21a.py has placed zonoid20.py next to this file)."""
import math
import unittest

import numpy as np

import zonoid20 as Z
from arm21a import WCharge, optimise_W, waterfill


class TestWaterfill(unittest.TestCase):
    def test_hand_cases(self):
        g = np.array([0.1, 0.5, 1.0])
        m = np.ones(3)
        self.assertAlmostEqual(waterfill(g, m, 2.2), 0.6, places=12)      # 2 lam + 1 = 2.2
        self.assertAlmostEqual(waterfill(g, m, 2.0), 0.5, places=12)
        self.assertAlmostEqual(waterfill(g, m, 4.5), 1.5, places=12)      # above every g
        self.assertLessEqual(waterfill(g, m, 1.6), 0.1 + 1e-12)           # sum g m = w: u = g

    def test_identity_and_minimality(self):
        rng = np.random.default_rng(1)
        for _ in range(200):
            k = int(rng.integers(1, 30))
            g = rng.random(k)
            m = rng.random(k) + 0.01
            w = float(np.sum(g * m)) + rng.random() * 2.0
            lam = waterfill(g, m, w)
            u = np.maximum(g, lam)
            self.assertAlmostEqual(float(np.sum(u * m)), w, places=10)
            W = float(np.sum(u ** 3 * m))
            # any other feasible u' = g + s, s >= 0, sum s m = w - sum g m
            s = rng.random(k)
            s *= (w - float(np.sum(g * m))) / float(np.sum(s * m))
            self.assertLessEqual(W, float(np.sum((g + s) ** 3 * m)) + 1e-12)


class TestCharge(unittest.TestCase):
    def test_hull_W_equals_J(self):
        e = Z.mesh(10)
        for M, cls in ((1, 0), (2, 1), (4, 0)):
            fam = Z.Family(M)
            Y = np.zeros((fam.C + 1, 10))
            Y[0] = 1.0
            Y[1 + cls] = 0.5
            tot = WCharge(fam).totals(Y, e)
            self.assertAlmostEqual(tot["W"], Z.hull_parts(0.5)[2], places=10)
            self.assertAlmostEqual(tot["F"], fam.J(Y, e), places=10)

    def test_inequalities_random(self):
        e = Z.mesh(12)
        rng = np.random.default_rng(2)
        for M in (1, 2, 4):
            fam = Z.Family(M)
            wc = WCharge(fam)
            for nm, Y in Z.start_bodies(fam, e, Z.L_HULL, rng, 3):
                if fam.admissibility(Y, e) < -1e-10:
                    continue          # the inequalities are claimed for admissible bodies only
                d = wc.parts(Y, e)
                self.assertLessEqual(float(np.max(d["W"] - d["F"])), 1e-11)
                self.assertLessEqual(float(np.max(d["H"] - d["W"])), 1e-11)
                self.assertLessEqual(float(np.max(d["SC"] - d["W"])), 1e-11)
                self.assertLessEqual(float(np.max(d["G"] - d["V"])), 1e-11)

    def test_gradient(self):
        e = Z.mesh(8)
        rng = np.random.default_rng(3)
        for M in (1, 2):
            fam = Z.Family(M)
            wc = WCharge(fam)
            Y = [Y for nm, Y in Z.start_bodies(fam, e, 0.5, rng, 1) if nm.startswith("random")][0]
            _, g = wc.IW_grad(Y, e)
            y = Y.ravel()
            for i in range(len(y)):
                d = np.zeros(len(y))
                d[i] = 1e-6
                fd = (wc.IW((y + d).reshape(Y.shape), e) - wc.IW((y - d).reshape(Y.shape), e)) / 2e-6
                self.assertLess(abs(fd - g.ravel()[i]), 1e-6, (M, i))


class TestOptimiserSmoke(unittest.TestCase):
    def test_runs(self):
        e = Z.mesh(8)
        rng = np.random.default_rng(4)
        fam = Z.Family(1)
        starts = Z.start_bodies(fam, e, 0.5, rng, 1)[:2]
        best, runs = optimise_W(fam, e, starts, maxiter=5, label="smoke")
        self.assertIsNotNone(best)
        self.assertGreaterEqual(best["slack"], -1e-8)
        self.assertLessEqual(best["IW"], best["J"] + 1e-12)
        self.assertTrue(math.isfinite(best["IW"]))
        self.assertEqual(len(runs), 2)


if __name__ == "__main__":
    unittest.main()
