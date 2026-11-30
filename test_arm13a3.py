#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13a3_coupled.py (PREREG-ARM13A3.md). Pure Python. Run: python -m unittest -v test_arm13a3

No tolerance here is a guess about an answer: the first test asks for exact equality of two implementations of
the same arithmetic; the others check orderings that hold by construction, the coupling inequality on bodies whose
level data are known in closed form, and soundness against the true cost of two explicit bodies."""
import math
import unittest

import lemma_b as L
import arm13a2_diag as D
import arm13a3_coupled as C

PI = math.pi
SMALL = {"nP": 8, "n_sub": 2, "nq": 40}


class SameAsArm13a(unittest.TestCase):
    def test_lambda_zero_matches_cell_bound_p(self):
        for name in ("ceiling", "cone"):
            for N, k in [(10, 0), (10, 3), (10, 9), (20, 11)]:
                args = C.path_cell(name, N, k)
                Pmin, Pmax = D.free_range(args[6], args[3])
                ref, _ = D.cell_bound_p(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
                val, _bk, bl = C.cell_bound_c(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
                self.assertEqual(val, ref, msg="%s N=%d k=%d" % (name, N, k))
                self.assertEqual(bl, 0.0)

    def test_lambda_zero_matches_lemma_b(self):
        args = C.path_cell("ceiling", 10, 4)
        ref = L.cell_bound(*args, D.KAPPAS, nP=8, n_sub=2, nq=40)
        Pmin, Pmax = D.free_range(args[6], args[3])
        val, _bk, _bl = C.cell_bound_c(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
        self.assertEqual(val, ref)


class Orderings(unittest.TestCase):
    def test_lambda_list(self):
        for kappa in (-3.0, 0.0, 0.5, 1.0, 6.0):
            p0 = L.psi(kappa, 0.0)
            lst = C.lambda_list(p0, C.LAMBDAS_ABS, C.LAMBDAS_REL)
            self.assertEqual(lst[0], 0.0)
            self.assertTrue(all(x >= 0.0 for x in lst))
            self.assertEqual(lst, sorted(lst))

    def test_coupled_never_lower(self):
        for name in ("ceiling", "cone"):
            for N, k in [(10, 2), (10, 7)]:
                args = C.path_cell(name, N, k)
                Pmin, Pmax = D.free_range(args[6], args[3])
                a, _, _ = C.cell_bound_c(*args, D.KAPPAS, Pmin, Pmax, nP=8, n_sub=2, nq=40)
                b, _, _ = C.cell_bound_c(*args, D.KAPPAS, Pmin, Pmax, lam_abs=C.LAMBDAS_ABS,
                                         lam_rel=C.LAMBDAS_REL, nP=8, n_sub=2, nq=40)
                self.assertGreaterEqual(b, a, msg="%s N=%d k=%d" % (name, N, k))


class CouplingInequality(unittest.TestCase):
    """Lemma E, P <= t w + 2A, on bodies with closed-form level data."""

    def test_equality_on_cone_and_ceiling(self):
        for i in range(1, 20):
            t = i / 20.0
            A, P, w = PI * (1 - t) ** 2, 2 * PI * (1 - t), 2 * PI * (1 - t)
            self.assertAlmostEqual(P, t * w + 2 * A, places=12)
            A, P, w = PI * (1 - t), PI * (2 - t), PI
            self.assertAlmostEqual(P, t * w + 2 * A, places=12)

    def test_holds_on_paraboloid(self):
        # u = 1 - |x|^2: K_t is the disk of radius sqrt(1 - t); A = pi (1 - t), w = pi, P = 2 pi sqrt(1 - t)
        for i in range(1, 100):
            t = i / 100.0
            A, P, w = PI * (1 - t), 2 * PI * math.sqrt(1 - t), PI
            self.assertLessEqual(P, t * w + 2 * A + 1e-12)

    def test_holds_on_power_cones(self):
        # u = 1 - |x|^q (q >= 1, concave): radius r = (1 - t)^(1/q), A = pi r^2, P = 2 pi r, w = -dA/dt
        for q in (1.0, 1.5, 2.0, 4.0 / 3.0, 3.0):
            for i in range(1, 100):
                t = i / 100.0
                r = (1 - t) ** (1.0 / q)
                A, P = PI * r * r, 2 * PI * r
                w = 2 * PI * r * r / (q * (1 - t))
                self.assertLessEqual(P, t * w + 2 * A + 1e-12, msg="q=%s t=%s" % (q, t))


class Soundness(unittest.TestCase):
    def test_small_coupled_runs_below_truth(self):
        for name in ("ceiling", "cone"):
            r = C.run(name, 10, SMALL, D.KAPPAS, True)
            self.assertTrue(r["all_finite"])
            self.assertLessEqual(r["max_excess_over_truth"], 1e-9, msg=name)


if __name__ == "__main__":
    unittest.main()
