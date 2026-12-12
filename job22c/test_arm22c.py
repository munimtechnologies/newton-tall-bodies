# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Unit tests for arm22c.py (only the new code: loader, logging tracker, quadrature check, description, and
the M = 32 -> M = 64 embedding it relies on). zonoid20.py and arm22a.py are downloaded by fetch22c.py first."""
import json
import os
import tempfile
import time
import unittest

import numpy as np

import arm22a as A
import arm22c as C
import zonoid20 as Z


def hull(fam, N, l):
    Y = np.zeros((fam.C + 1, N))
    Y[0] = 1.0
    Y[1] = l
    return Y


class TestNew(unittest.TestCase):
    def setUp(self):
        self._saved = (A.Tracker, C.LoggingTracker.every, C.LoggingTracker.checkpoint_every,
                       C.LoggingTracker.checkpoint_dir, C.LoggingTracker.label)

    def tearDown(self):
        (A.Tracker, C.LoggingTracker.every, C.LoggingTracker.checkpoint_every,
         C.LoggingTracker.checkpoint_dir, C.LoggingTracker.label) = self._saved

    def test_load_m32(self):
        e = Z.mesh(6)
        Y = np.arange(18, dtype=float).reshape(3, 6)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22c-test-") as d:
            p = os.path.join(d, "r.json")
            with open(p, "w") as f:
                json.dump({"measure": {"M32": {"M": 2, "mesh": e.tolist(), "slopes": Y.tolist(), "J": 1.25}}}, f)
            M, e2, Y2, J = C.load_m32(p)
        self.assertEqual(M, 2)
        self.assertTrue(np.array_equal(e2, e))
        self.assertTrue(np.array_equal(Y2, Y))
        self.assertEqual(J, 1.25)

    def test_record_constants(self):
        self.assertLess(C.RECORD_7E, C.RECORD_8)
        self.assertLess(C.RECORD_8, C.M32_J)
        self.assertAlmostEqual(C.RECORD_7E, 2.1397761001653411, places=15)

    def test_optimise_logs_and_checkpoints(self):
        fam = Z.Family(1)
        N = 10
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        J0 = fam.J(Y0, e)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22c-test-") as d:
            C.LoggingTracker.every = 1
            C.LoggingTracker.checkpoint_every = 1
            C.LoggingTracker.checkpoint_dir = d
            Yb, rec = C.optimise(fam, e, Y0, time.time() + 120.0, "smoke")
            self.assertEqual(Yb.shape, Y0.shape)
            self.assertGreaterEqual(len(rec["trajectory"]), 1)
            self.assertEqual(len(rec["trajectory"]), rec["callback_iterations"])
            vals = [t[2] for t in rec["trajectory"]]
            self.assertTrue(all(b <= a + 1e-15 for a, b in zip(vals[:-1], vals[1:])))   # best value never rises
            self.assertLessEqual(fam.J(Yb, e), J0 + 1e-15)
            self.assertGreaterEqual(fam.admissibility(Yb, e), C.TOL)
            with open(os.path.join(d, "checkpoint_smoke.json")) as f:
                ck = json.load(f)
            self.assertEqual(ck["M"], 1)
            self.assertEqual(ck["N"], N)
            Yc = np.array(ck["slopes"], float)
            self.assertEqual(Yc.shape, Y0.shape)
            self.assertAlmostEqual(fam.J(Yc, np.array(ck["mesh"], float)), ck["J"], places=13)
            self.assertFalse(os.path.exists(os.path.join(d, "checkpoint_smoke.json.tmp")))

    def test_optimise_deadline(self):
        fam = Z.Family(2)
        N = 8
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.5)
        C.LoggingTracker.checkpoint_dir = None
        Yb, rec = C.optimise(fam, e, Y0, time.time() - 1.0, "deadline")
        self.assertLessEqual(rec["callback_iterations"], 1)
        self.assertLessEqual(len(rec["trajectory"]), 1)
        self.assertLessEqual(fam.J(Yb, e), fam.J(Y0, e) + 1e-15)

    def test_quad_check_small(self):
        rng = np.random.default_rng(1)
        e = Z.mesh(6)
        for M in (8, 64):
            fam = Z.Family(M)
            Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.1 * rng.random((fam.C, 6)) / M])
            self.assertLess(C.quad_check(fam, e, Y), 1e-10)

    def test_embed_32_to_64(self):
        rng = np.random.default_rng(2)
        e = Z.mesh(6)
        f32, f64 = Z.Family(32), Z.Family(64)
        self.assertEqual(f32.C, 17)
        self.assertEqual(f64.C, 33)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.01 * rng.random((f32.C, 6))])
        Y64 = f64.embed_from(f32, Y)
        self.assertEqual(Y64.shape, (34, 6))
        self.assertAlmostEqual(f64.J(Y64, e), f32.J(Y, e), places=11)
        self.assertAlmostEqual(f64.admissibility(Y64, e), f32.admissibility(Y, e), places=11)

    def test_describe_and_line(self):
        fam = Z.Family(4)
        e = Z.mesh(12)
        d = C.describe(fam, e, hull(fam, 12, 0.45), "h")
        self.assertAlmostEqual(d["below_7e_by"], C.RECORD_7E - d["J"], places=15)
        self.assertAlmostEqual(d["below_M32_by"], C.M32_J - d["J"], places=15)
        s = C.line(d)
        self.assertIn("below_7e=", s)
        self.assertIn("below_M32=", s)


if __name__ == "__main__":
    unittest.main()
