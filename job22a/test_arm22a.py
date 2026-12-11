# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Unit tests for arm22a.py (only the new code: loader, driver, repair, description)."""
import json
import os
import tempfile
import time
import unittest

import numpy as np

import arm22a as A
import zonoid20 as Z


def hull(fam, N, l):
    Y = np.zeros((fam.C + 1, N))
    Y[0] = 1.0
    Y[1] = l
    return Y


class TestNew(unittest.TestCase):
    def test_load_body(self):
        e = Z.mesh(6)
        Y = np.arange(12, dtype=float).reshape(2, 6)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22-test-") as d:
            p = os.path.join(d, "r.json")
            with open(p, "w") as f:
                json.dump({"measure": {"M16": {"best": {"M": 1, "mesh": e.tolist(), "slopes": Y.tolist(),
                                                        "J": 1.25}}}}, f)
            M, e2, Y2, J = A.load_body(p, "M16")
        self.assertEqual(M, 1)
        self.assertTrue(np.array_equal(e2, e))
        self.assertTrue(np.array_equal(Y2, Y))
        self.assertEqual(J, 1.25)

    def test_describe_hull(self):
        fam = Z.Family(4)
        e = Z.mesh(12)
        d = A.describe(fam, e, hull(fam, 12, 0.45), "h")
        self.assertAlmostEqual(d["l"], 0.45, places=12)
        self.assertEqual(d["disk_gone_at"], 1.0)
        self.assertLess(d["split_error"], 1e-10)
        self.assertGreaterEqual(d["slack"], -1e-12)

    def test_repair(self):
        fam = Z.Family(2)
        N = 8
        e = Z.mesh(N)
        safe = hull(fam, N, 0.4)
        bad = safe.copy()
        bad[1, 3] += 2.0                 # front at theta = 0 would move backwards: not admissible
        shp = safe.shape
        self.assertLess(fam.admissibility(bad, e), -1e-3)
        y, s = A.repair(fam, e, bad, safe)
        self.assertIsNotNone(y)
        self.assertGreater(s, 0.0)
        self.assertLessEqual(s, 1.0)
        self.assertGreaterEqual(fam.admissibility(y.reshape(shp), e), -1e-12)
        y0, s0 = A.repair(fam, e, safe, safe)
        self.assertEqual(s0, 0.0)

    def test_driver_improves_and_stays_admissible(self):
        fam = Z.Family(1)
        N = 10
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        J0 = fam.J(Y0, e)
        y, J, rec = A.run_slsqp(fam, e, Y0, 60, time.time() + 120.0, "smoke")
        self.assertIsNotNone(y)
        self.assertLessEqual(J, J0 + 1e-15)
        self.assertGreaterEqual(fam.admissibility(y.reshape(Y0.shape), e), A.TOL)
        self.assertAlmostEqual(J, fam.J(y.reshape(Y0.shape), e), places=14)

    def test_driver_deadline(self):
        fam = Z.Family(2)
        N = 8
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.5)
        J0 = fam.J(Y0, e)
        y, J, rec = A.run_slsqp(fam, e, Y0, 500, time.time() - 1.0, "deadline")
        self.assertIsNotNone(y)
        self.assertLessEqual(J, J0 + 1e-15)
        self.assertLessEqual(rec["callback_iterations"], 1)

    def test_quad_check_small(self):
        fam = Z.Family(8)
        e = Z.mesh(6)
        rng = np.random.default_rng(1)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, 6)), 0.1 * rng.random((fam.C, 6))])
        self.assertLess(A.quad_check(fam, e, Y), 1e-10)


if __name__ == "__main__":
    unittest.main()
