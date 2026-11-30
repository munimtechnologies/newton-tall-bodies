#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13a2_diag.py (PREREG-ARM13A2.md). Pure Python. Run: python -m unittest -v test_arm13a2

No tolerance here is a guess about an answer: the first test asks for exact equality of two implementations
of the same arithmetic, the others check orderings that hold by construction."""
import math
import unittest

import lemma_b as L
import arm13a2_diag as D

PI = math.pi


def ceiling_cell(N, k):
    t0, t1 = k / float(N), (k + 1) / float(N)
    anchors = [(0.0, 1.0)]
    slope = 0.0
    if k >= 1:
        tm = (k - 1) / float(N)
        anchors += [(tm, 1.0 - tm), (t0, 1.0 - t0)]
        slope = ((1.0 - tm) - (1.0 - t0)) * N
    A0, A1 = PI * (1.0 - t0), PI * (1.0 - t1)
    return t0, t1, A1, A0, A0 - A1, A0 - A1, 1.0 - t1, 1.0 - t0, slope, anchors


class SameAsLemmaB(unittest.TestCase):
    def test_free_range_matches_cell_bound(self):
        for N, k in [(10, 0), (10, 3), (10, 9), (20, 11)]:
            args = ceiling_cell(N, k)
            ref = L.cell_bound(*args, D.KAPPAS, nP=8, n_sub=2, nq=40)
            Pmin, Pmax = D.free_range(args[6], args[3])
            val, _bk = D.cell_bound_p(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
            self.assertEqual(val, ref, msg="N=%d k=%d" % (N, k))


class Orderings(unittest.TestCase):
    def test_dense_is_superset(self):
        self.assertTrue(set(D.KAPPAS) <= set(D.DENSE))
        self.assertEqual(D.DENSE, sorted(D.DENSE))

    def test_dense_never_lower(self):
        args = ceiling_cell(10, 5)
        Pmin, Pmax = D.free_range(args[6], args[3])
        a, _ = D.cell_bound_p(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
        b, _ = D.cell_bound_p(*args, D.DENSE, Pmin, Pmax, nP=8, n_sub=2, nq=40)
        self.assertGreaterEqual(b, a)

    def test_known_range_inside_free_range(self):
        for N in (10, 40):
            for k in range(N):
                args = ceiling_cell(N, k)
                Pmin, Pmax = D.free_range(args[6], args[3])
                t0, t1 = args[0], args[1]
                self.assertLessEqual(Pmin, PI * (2.0 - t1) + 1e-12)
                self.assertGreaterEqual(Pmax, PI * (2.0 - t0) - 1e-12)

    def test_small_run_is_finite_and_below_truth(self):
        r = D.run(10, {"nP": 8, "n_sub": 2, "nq": 40}, D.KAPPAS, "free")
        self.assertTrue(r["all_finite"])
        self.assertLessEqual(r["max_excess_over_truth"], 1e-9)


if __name__ == "__main__":
    unittest.main()
