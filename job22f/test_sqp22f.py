# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Unit tests for sqp22f.py (the new code: finite-difference Hessian, convex model, exact row filter, Clarabel QP
step, trust-region SQP, checkpoints, outcome rule, pins). zonoid20.py and arm22a.py are downloaded by fetch22e.py
first. Small families only (seconds)."""
import sqp22f as S  # first: sets the BLAS thread count before numpy loads

import json
import os
import tempfile
import time
import unittest

import numpy as np
from scipy import sparse
from scipy.optimize import minimize

import zonoid20 as Z


def hull(fam, N, l):
    Y = np.zeros((fam.C + 1, N))
    Y[0] = 1.0
    Y[1] = l
    return Y


def random_body(fam, N, seed):
    rng = np.random.default_rng(seed)
    return np.vstack([0.9 + 0.2 * rng.random((1, N)), 0.1 * rng.random((fam.C, N)) / max(1, fam.M)])


class Constants(unittest.TestCase):
    def test_order(self):
        self.assertLess(S.RECORD_7G, S.LZ)
        self.assertLess(S.LZ, S.M32C_J)
        self.assertLess(S.TRAJ_22E_IT80[1], S.TRAJ_22E_IT10[1])
        self.assertLess(S.TRAJ_22E_IT10[1], S.M32C_J)

    def test_pins(self):
        self.assertTrue(S.check_pins({"numpy": "2.1.3", "scipy": "1.14.1", "clarabel": "0.11.1"}))
        self.assertFalse(S.check_pins({"numpy": "2.1.3", "scipy": "1.14.1", "clarabel": "0.11.0"}))
        self.assertFalse(S.check_pins({"numpy": "2.1.3", "scipy": "1.14.1"}))

    def test_outcome(self):
        self.assertEqual(S.outcome_of(S.RECORD_7G - 1e-6, True), "record candidate")
        self.assertEqual(S.outcome_of(S.LZ - 1e-6, True), "below LZ")
        self.assertEqual(S.outcome_of(S.M32C_J - 2e-5, True), "progress")
        self.assertEqual(S.outcome_of(S.M32C_J - 2e-5, False), "gate failure")
        self.assertEqual(S.outcome_of(S.M32C_J, True), "stall")

    def test_first_time(self):
        its = [{"J_best": 3.0, "seconds": 1.0}, {"J_best": 2.0, "seconds": 5.0}, {"J_best": 1.0, "seconds": 9.0}]
        self.assertEqual(S.first_time_at_most(its, 2.0), 5.0)
        self.assertIsNone(S.first_time_at_most(its, 0.5))


class Hessian(unittest.TestCase):
    def test_matches_second_difference_and_is_symmetric(self):
        for M, N in ((4, 6), (8, 5)):
            fam = Z.Family(M)
            e = Z.mesh(N)
            y = random_body(fam, N, M).ravel()
            H, asym = S.hessian_fd(fam, e, y)
            self.assertEqual(H.shape, (len(y), len(y)))
            self.assertLess(asym, 1e-6)
            self.assertTrue(np.allclose(H, H.T, atol=0.0, rtol=0.0))
            self.assertLess(S.hessian_check(fam, e, y, H, np.random.default_rng(5), k=4), 1e-6)

    def test_check_detects_a_wrong_hessian(self):
        fam = Z.Family(4)
        e = Z.mesh(6)
        y = random_body(fam, 6, 1).ravel()
        H, _ = S.hessian_fd(fam, e, y)
        c = 1.0 + float(np.abs(H).sum())          # >= 1 + |u'Hu| for unit u, so the gap is > 1/2
        self.assertGreater(S.hessian_check(fam, e, y, H + c * np.eye(len(y)), np.random.default_rng(5)), 0.4)

    def test_convexify(self):
        rng = np.random.default_rng(3)
        Q, _ = np.linalg.qr(rng.standard_normal((6, 6)))
        H = (Q * np.array([-2.0, -1e-3, 0.0, 1.0, 2.0, 5.0])) @ Q.T
        B, info = S.convexify(H)
        w = np.linalg.eigvalsh(B)
        self.assertGreaterEqual(w[0], 0.5 * info["floor"])
        self.assertEqual(info["clipped"], 3)
        self.assertAlmostEqual(info["lam_min"], -2.0, places=10)
        P = (Q * np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])) @ Q.T
        B2, info2 = S.convexify(P)
        self.assertEqual(info2["clipped"], 0)
        self.assertLess(np.max(np.abs(B2 - P)), 1e-12)


class RowFilter(unittest.TestCase):
    def test_rows_outside_the_filter_cannot_go_negative(self):
        rng = np.random.default_rng(7)
        G = rng.standard_normal((400, 12))
        s = np.abs(rng.standard_normal(400))
        norm1 = np.abs(G).sum(axis=1)
        for delta in (1e-3, 0.05, 0.5):
            F = S.rows_in_reach(s, norm1, delta)
            out = np.setdiff1d(np.arange(400), F)
            for _ in range(200):
                d = delta * np.sign(rng.standard_normal(12)) * rng.random(12)
                self.assertTrue(np.all(s[out] + G[out] @ d >= 0.0))
        self.assertEqual(len(S.rows_in_reach(np.array([-1e-14, 0.0]), np.array([1.0, 1.0]), 0.0)), 2)


class QPStep(unittest.TestCase):
    def test_step_is_feasible_and_decreases_the_model(self):
        import clarabel
        fam = Z.Family(4)
        N = 8
        e = Z.mesh(N)
        y = hull(fam, N, 0.45).ravel()
        shp = (fam.C + 1, N)
        self.assertGreaterEqual(fam.admissibility(y.reshape(shp), e), S.TOL)
        Gm, cvec, E, rhs = fam.constraints(e)
        J, g = S.fg(fam, e, y, shp)
        H, _ = S.hessian_fd(fam, e, y)
        B, _ = S.convexify(H)
        s = Gm @ y + cvec
        delta = 0.05
        F = S.rows_in_reach(s, np.abs(Gm).sum(axis=1), delta)
        d, info = S.qp_step(clarabel, g, B, sparse.csr_matrix(Gm)[F], s[F], sparse.csr_matrix(E), rhs - E @ y,
                            delta)
        self.assertIsNotNone(d, info)
        self.assertLessEqual(np.max(np.abs(d)), delta * (1 + 1e-6))
        self.assertLess(np.max(np.abs(E @ d - (rhs - E @ y))), 1e-9)
        self.assertGreaterEqual(np.min(Gm @ (y + d) + cvec), -1e-8)
        self.assertGreater(-(g @ d + 0.5 * d @ B @ d), 0.0)


class SQP(unittest.TestCase):
    def _slsqp(self, fam, e, Y0):
        N = len(e) - 1
        shp = (fam.C + 1, N)
        Gm, cvec, E, rhs = fam.constraints(e)
        res = minimize(lambda x: S.fg(fam, e, x, shp), Y0.ravel(), jac=True, method="SLSQP",
                       constraints=[{"type": "ineq", "fun": lambda x: Gm @ x + cvec, "jac": lambda x: Gm},
                                    {"type": "eq", "fun": lambda x: E @ x - rhs, "jac": lambda x: E}],
                       options={"maxiter": 1000, "ftol": 1e-14})
        if fam.admissibility(res.x.reshape(shp), e) >= S.TOL:
            return fam.J(res.x.reshape(shp), e)
        return float("inf")

    def test_small_family_converges_and_matches_slsqp(self):
        fam = Z.Family(4)
        N = 8
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        J0 = fam.J(Y0, e)
        shp = (fam.C + 1, N)
        saved = S.Tracker22f.ckpt_path
        try:
            S.Tracker22f.ckpt_path = None
            tr = S.Tracker22f(fam, e, shp, time.time() + 240.0)
            out = S.sqp(fam, e, Y0, time.time() + 240.0, tr)
        finally:
            S.Tracker22f.ckpt_path = saved
        self.assertIsNotNone(tr.best_y)
        Yb = tr.best_y.reshape(shp)
        self.assertLess(fam.J(Yb, e), J0 - 1e-6)
        self.assertGreaterEqual(fam.admissibility(Yb, e), S.TOL)
        self.assertIn(out["stop"], ("converged", "stalled", "stalled_small_radius", "deadline", "max_iterations"))
        self.assertGreaterEqual(out["n_iterations"], 1)
        self.assertLessEqual(fam.J(Yb, e), self._slsqp(fam, e, Y0) + 1e-6)

    def test_deadline(self):
        fam = Z.Family(2)
        N = 6
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.5)
        tr = S.Tracker22f(fam, e, (fam.C + 1, N), time.time() - 1.0)
        out = S.sqp(fam, e, Y0, time.time() - 1.0, tr)
        self.assertEqual(out["stop"], "deadline")
        self.assertLessEqual(tr.best_J, fam.J(Y0, e) + 1e-15)


class Checkpoints(unittest.TestCase):
    def test_round_trip_and_refusals(self):
        fam = Z.Family(4)
        e = Z.mesh(6)
        Y = hull(fam, 6, 0.45)
        J = fam.J(Y, e)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22f-test-") as d:
            p = os.path.join(d, "ck.json")
            S.write_checkpoint(p, fam, e, Y, J, fam.admissibility(Y, e), 7)
            self.assertFalse(os.path.exists(p + ".tmp"))
            Y2, info = S.load_checkpoint(p, fam, e)
            self.assertIsNotNone(Y2, info)
            self.assertTrue(np.array_equal(Y2, Y))
            self.assertEqual(info["iterations"], 7)
            self.assertIsNone(S.load_checkpoint(p, Z.Family(8), e)[0])
            with open(p) as f:
                ck = json.load(f)
            ck["J"] = J + 1e-9
            with open(p, "w") as f:
                json.dump(ck, f)
            self.assertIsNone(S.load_checkpoint(p, fam, e)[0])
            Y5, info5 = S.load_checkpoint(os.path.join(d, "missing.json"), fam, e)
            self.assertIsNone(Y5)
            self.assertIn("error", info5)

    def test_sqp_writes_a_checkpoint(self):
        fam = Z.Family(4)
        N = 8
        e = Z.mesh(N)
        Y0 = hull(fam, N, 0.45)
        saved = S.Tracker22f.ckpt_path
        try:
            with tempfile.TemporaryDirectory(prefix="mv2-arm22f-test-") as d:
                p = os.path.join(d, S.CKPT_NAME)
                S.Tracker22f.ckpt_path = p
                tr = S.Tracker22f(fam, e, (fam.C + 1, N), time.time() + 120.0)
                S.sqp(fam, e, Y0, time.time() + 120.0, tr, max_iters=5)
                Yc, info = S.load_checkpoint(p, fam, e)
                self.assertIsNotNone(Yc, info)
                self.assertAlmostEqual(info["J"], tr.best_J, places=13)
                self.assertEqual(tr.ckpt_errors, 0)
        finally:
            S.Tracker22f.ckpt_path = saved

    def test_quad_check_small(self):
        e = Z.mesh(6)
        fam = Z.Family(8)
        self.assertLess(S.quad_check(fam, e, random_body(fam, 6, 1)), 1e-10)


if __name__ == "__main__":
    unittest.main()
