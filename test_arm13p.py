#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13p_path.py (PREREG-ARM13P.md). Pure Python. Run: python -m unittest -v test_arm13p

The first test asks for exact equality with the graded arm 13a3 code on the ceiling and cone paths; the others
check the stored paths, the interpolation, the inradius profiles and the two-dimensional cell charge against
closed forms. Temporary files go through tempfile.TemporaryDirectory."""
import json
import math
import os
import tempfile
import unittest

import arm13a2_diag as D
import arm13a3_coupled as C
import arm13p_path as P

PI = math.pi
SMALL = {"nP": 8, "n_sub": 2, "nq": 40}


class SameAsArm13a3(unittest.TestCase):
    def test_cell_args_match_path_cell(self):
        for name, A_fn in (("ceiling", P.ceiling_A), ("cone", P.cone_A)):
            for N, k in [(10, 0), (10, 1), (10, 5), (20, 19)]:
                self.assertEqual(P.cell_args(A_fn, P.line_rho, N, k), C.path_cell(name, N, k))

    def test_run_matches_arm13a3_run(self):
        for name, A_fn in (("ceiling", P.ceiling_A), ("cone", P.cone_A)):
            ref = C.run(name, 6, SMALL, C.DENSE, True)
            got = P.run_path(A_fn, P.line_rho, 6, SMALL)
            self.assertEqual(got["inradius"], ref["total"], msg=name)


class Paths(unittest.TestCase):
    def test_stored_paths(self):
        for key, lo, hi in ((P.KEY_ELEM, 1.44, 1.442), (P.KEY_BOG, 1.459, 1.461)):
            ts, As, dpv = P.load_path(key)
            self.assertTrue(lo <= dpv <= hi, msg=key)
            self.assertEqual(len(ts), 101)
            self.assertEqual(ts[0], 0.0)
            self.assertEqual(ts[-1], 1.0)
            for i, t in enumerate(ts):
                self.assertEqual(t, i / 100.0)
            self.assertEqual(As[0], PI)
            self.assertEqual(As[-1], 0.0)
            self.assertTrue(all(b <= a for a, b in zip(As, As[1:])), msg=key)
            for t, a in zip(ts, As):            # A(t) >= pi (1 - t)^2 (the base disk scaled), up to a grid cell
                self.assertGreaterEqual(a, PI * (1 - t) ** 2 - 1e-3, msg="%s t=%s" % (key, t))

    def test_table_fn(self):
        f = P.table_fn([0.0, 0.5, 1.0], [3.0, 1.0, 0.0])
        self.assertEqual(f(0.0), 3.0)
        self.assertEqual(f(0.5), 1.0)
        self.assertEqual(f(1.0), 0.0)
        self.assertAlmostEqual(f(0.25), 2.0, places=15)
        self.assertAlmostEqual(f(0.75), 0.5, places=15)
        ts, As, _ = P.load_path(P.KEY_ELEM)
        g = P.table_fn(ts, As)
        for N in (25, 50, 100):
            for k in range(N + 1):
                self.assertEqual(g(k / float(N)), As[k * (100 // N)])
        with self.assertRaises(ValueError):
            P.table_fn([0.0, 0.0], [1.0, 1.0])


class Profiles(unittest.TestCase):
    def test_rho_profiles(self):
        ts, As, _ = P.load_path(P.KEY_ELEM)
        A = P.table_fn(ts, As)
        for kind in P.RHO_KINDS:
            r = P.rho_fn(kind, A)
            self.assertEqual(r(0.0), 1.0, msg=kind)
            prev = 2.0
            for i in range(201):
                t = i / 200.0
                v = r(t)
                self.assertGreaterEqual(v, 1.0 - t - 1e-3, msg="%s t=%s" % (kind, t))
                self.assertLessEqual(PI * v * v, A(t) * (1 + 1e-12) + 1e-15, msg="%s t=%s" % (kind, t))
                self.assertLessEqual(v, prev + 1e-15, msg="%s t=%s" % (kind, t))
                prev = v
        r0 = P.rho_fn("c0", A)
        rmax = P.rho_fn("max", A)
        for i in range(101):
            self.assertLessEqual(r0(i / 100.0), rmax(i / 100.0))
        with self.assertRaises(ValueError):
            P.rho_fn("nope", A)


class TwoD(unittest.TestCase):
    def test_charge_2d_on_ceiling(self):
        # A = pi (1 - t): w = pi, t1 w + 2 A(t0) = pi (2 - 2 t0 + t1), U = min(4 + 2 A(t0), 2 pi)
        N = 20
        tot = 0.0
        for k in range(N):
            t0, t1 = k / float(N), (k + 1) / float(N)
            c = P.charge_2d(t0, t1, P.ceiling_A(t0), P.ceiling_A(t1))
            den = min(4.0 + 2.0 * PI * (1.0 - t0), 2.0 * PI, PI * (2.0 - 2.0 * t0 + t1))
            self.assertAlmostEqual(c, (t1 - t0) * PI ** 3 / den ** 2, places=12)
            tot += c
        self.assertLess(tot, PI / 2.0)
        self.assertAlmostEqual(P.continuum_2d(P.ceiling_A, n=4000), PI / 2.0, places=6)

    def test_charge_2d_zero_drop(self):
        self.assertEqual(P.charge_2d(0.1, 0.2, 1.0, 1.0), 0.0)

    def test_cone_continuum(self):
        # cone: w = 2 pi (1 - t), A = pi (1 - t)^2, t w + 2 A = 2 pi (1 - t) <= U(A); integrand = 2 pi (1 - t)
        self.assertAlmostEqual(P.continuum_2d(P.cone_A, n=4000), PI, places=5)

    def test_combined_and_gain(self):
        ts, As, _ = P.load_path(P.KEY_ELEM)
        A = P.table_fn(ts, As)
        r = P.run_path(A, P.rho_fn("c0", A), 5, SMALL)
        for c in r["cells"]:
            self.assertEqual(c["combined"], max(c["inradius"], c["two_d"]))
        self.assertGreaterEqual(r["gain"], 0.0)
        self.assertAlmostEqual(r["combined"], sum(c["combined"] for c in r["cells"]), places=12)


class Soundness(unittest.TestCase):
    def test_cone_cells_below_truth(self):
        r = P.run_path(P.cone_A, P.line_rho, 8, SMALL, P.A13.PATHS["cone"]["truth_cell"])
        self.assertTrue(r["all_finite"])
        self.assertLessEqual(r["max_excess_over_truth"], 1e-9)


class Summary(unittest.TestCase):
    def test_outcome_rule(self):
        def fake(gain):
            return {"combined": 1.0, "inradius": 1.0, "two_d": 1.0 - gain, "gain": gain}
        res = {"paths": {}, "runs": {"E100": fake(0.02), "E100c05": fake(0.05), "E100c1": fake(0.04),
                                     "E100max": fake(0.005)}}
        s = P.summarise(res, False)
        self.assertEqual(s["Gmin_100_rho"], "E100max")
        self.assertEqual(s["outcome"], "dead")
        res["runs"]["E100max"] = fake(0.031)
        res["runs"]["E100"] = fake(0.04)
        self.assertEqual(P.summarise(res, False)["outcome"], "alive")
        res["runs"]["E100"] = fake(0.02)
        self.assertEqual(P.summarise(res, False)["outcome"], "unclear")

    def test_quick_main_writes_results(self):
        with tempfile.TemporaryDirectory(prefix="mv2-arm13p-test-") as tmp:
            self.assertEqual(P.main(["arm13p_path.py", tmp, "quick"]), 0)
            with open(os.path.join(tmp, "arm13p_results.json")) as fh:
                res = json.load(fh)
            self.assertIn("E10", res["runs"])
            self.assertTrue(res["summary"]["quick"])


if __name__ == "__main__":
    unittest.main()
