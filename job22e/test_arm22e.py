# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Unit tests for arm22e.py (the new code: working-set selection, working-set SLSQP, checkpoints and resume,
outcome rule, pins). zonoid20.py and arm22a.py are downloaded by fetch22e.py first."""
import json
import os
import tempfile
import time
import unittest

import numpy as np

import arm22e as X
import zonoid20 as Z


def hull(fam, N, l):
    Y = np.zeros((fam.C + 1, N))
    Y[0] = 1.0
    Y[1] = l
    return Y


class Constants(unittest.TestCase):
    def test_order(self):
        self.assertLess(X.RECORD_7F, X.LZ)
        self.assertLess(X.LZ, X.M32C_J)
        self.assertLess(X.M32C_J - X.LZ, 1e-5)

    def test_pins(self):
        self.assertTrue(X.check_pins({"numpy": "2.1.3", "scipy": "1.14.1"}))
        self.assertFalse(X.check_pins({"numpy": "2.5.5", "scipy": "1.14.1"}))
        self.assertFalse(X.check_pins({"numpy": "2.1.3", "scipy": "1.18.1"}))

    def test_outcome(self):
        self.assertEqual(X.outcome_of(X.RECORD_7F - 1e-6, True), "record candidate")
        self.assertEqual(X.outcome_of(X.LZ - 1e-6, True), "below LZ")
        self.assertEqual(X.outcome_of(X.M32C_J - 2e-5, False), "gate failure")
        self.assertEqual(X.outcome_of(X.M32C_J, True), "stall")


class WorkingSet(unittest.TestCase):
    def test_select_rows(self):
        s = np.array([-1.0, 0.0, 1e-3, 1.0])
        W = np.array([False, False, False, True])
        self.assertTrue(np.array_equal(X.select_rows(s, W, 5e-3), [True, True, True, True]))
        self.assertTrue(np.array_equal(X.select_rows(np.array([0.1, 0.01]), np.zeros(2, bool), 5e-3),
                                       [False, False]))

    def _run(self, M, N, tau, seconds=120.0, round_iters=60):
        fam = Z.Family(M)
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        J0 = fam.J(Y0, e)
        shp = (fam.C + 1, N)
        tr = X.Tracker22e(fam, e, shp, time.time() + seconds)
        ws = X.ws_slsqp(fam, e, Y0, time.time() + seconds, tr, tau=tau, round_iters=round_iters)
        return fam, e, J0, tr, ws

    def test_small_family_improves_and_stays_admissible(self):
        for tau in (5e-3, 1e-9):
            fam, e, J0, tr, ws = self._run(4, 8, tau)
            self.assertIsNotNone(tr.best_y)
            Yb = tr.best_y.reshape(fam.C + 1, len(e) - 1)
            self.assertLessEqual(fam.J(Yb, e), J0 + 1e-15)
            self.assertGreaterEqual(fam.admissibility(Yb, e), X.TOL)
            self.assertGreaterEqual(len(ws["rounds"]), 1)
            rows = [r["rows"] for r in ws["rounds"]]
            self.assertTrue(all(b >= a for a, b in zip(rows[:-1], rows[1:])))     # the set only grows
            self.assertLessEqual(ws["rows_final"], ws["rows_total"])
            self.assertIn(ws["stop"], ("converged", "stalled", "deadline"))

    def test_deadline(self):
        fam = Z.Family(2)
        N = 6
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.5)
        tr = X.Tracker22e(fam, e, (fam.C + 1, N), time.time() - 1.0)
        ws = X.ws_slsqp(fam, e, Y0, time.time() - 1.0, tr)
        self.assertEqual(ws["stop"], "deadline")
        self.assertLessEqual(tr.best_J, fam.J(Y0, e) + 1e-15)


class Checkpoints(unittest.TestCase):
    def test_round_trip_and_refusals(self):
        fam = Z.Family(4)
        e = Z.mesh(6)
        Y = hull(fam, 6, 0.45)
        J = fam.J(Y, e)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22e-test-") as d:
            p = os.path.join(d, "ck.json")
            X.write_checkpoint(p, fam, e, Y, J, fam.admissibility(Y, e), 7)
            self.assertFalse(os.path.exists(p + ".tmp"))
            Y2, info = X.load_checkpoint(p, fam, e)
            self.assertIsNotNone(Y2, info)
            self.assertTrue(np.array_equal(Y2, Y))
            self.assertEqual(info["iterations"], 7)
            Y3, info3 = X.load_checkpoint(p, Z.Family(8), e)            # wrong family
            self.assertIsNone(Y3)
            with open(p) as f:
                ck = json.load(f)
            ck["J"] = J + 1e-9                                           # value does not reproduce
            with open(p, "w") as f:
                json.dump(ck, f)
            Y4, info4 = X.load_checkpoint(p, fam, e)
            self.assertIsNone(Y4)
            Y5, info5 = X.load_checkpoint(os.path.join(d, "missing.json"), fam, e)
            self.assertIsNone(Y5)
            self.assertIn("error", info5)

    def test_tracker_writes_checkpoint(self):
        fam = Z.Family(4)
        N = 8
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        saved = (X.Tracker22e.ckpt_path, X.Tracker22e.every)
        try:
            with tempfile.TemporaryDirectory(prefix="mv2-arm22e-test-") as d:
                p = os.path.join(d, X.CKPT_NAME)
                X.Tracker22e.ckpt_path = p
                X.Tracker22e.every = 1
                tr = X.Tracker22e(fam, e, (fam.C + 1, N), time.time() + 120.0)
                X.ws_slsqp(fam, e, Y0, time.time() + 120.0, tr, round_iters=40)
                Yc, info = X.load_checkpoint(p, fam, e)
                self.assertIsNotNone(Yc, info)
                self.assertAlmostEqual(info["J"], tr.best_J, places=13)
                self.assertEqual(tr.ckpt_errors, 0)
        finally:
            X.Tracker22e.ckpt_path, X.Tracker22e.every = saved

    def test_embed_32_to_64(self):
        rng = np.random.default_rng(2)
        e = Z.mesh(6)
        f32, f64 = Z.Family(32), Z.Family(64)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.01 * rng.random((f32.C, 6))])
        Y64 = f64.embed_from(f32, Y)
        self.assertAlmostEqual(f64.J(Y64, e), f32.J(Y, e), places=11)

    def test_quad_check_small(self):
        rng = np.random.default_rng(1)
        e = Z.mesh(6)
        fam = Z.Family(8)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.1 * rng.random((fam.C, 6)) / 8])
        self.assertLess(X.quad_check(fam, e, Y), 1e-10)


if __name__ == "__main__":
    unittest.main()
