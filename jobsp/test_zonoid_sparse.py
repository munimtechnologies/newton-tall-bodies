# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name; desk-checked only.
"""Tests for zonoid_sparse.py against zonoid20.Family.constraints (v0.9.19, fetched by sha256 by fetchsp.py)."""
import unittest

import numpy as np

import zonoid20 as Z
import zonoid_sparse as S

FAMILIES = ((1, True), (2, True), (3, False), (4, True), (5, False), (8, True), (16, True))
MESHES = (1, 2, 5)
OPTIONS = ((None, False), (0.5, False), (None, True), (0.3, True))


class Assembly(unittest.TestCase):
    def test_bitwise_equal_to_dense(self):
        for M, sym in FAMILIES:
            fam = Z.Family(M, symmetric=sym)
            for N in MESHES:
                e = Z.mesh(N)
                for l_fix, fix_A in OPTIONS:
                    with self.subTest(M=M, sym=sym, N=N, l_fix=l_fix, fix_A=fix_A):
                        Gm, cvec, E, rhs = fam.constraints(e, l_fix=l_fix, fix_A=fix_A)
                        Gs, cs, Es, rs = S.constraints_sparse(fam, e, l_fix=l_fix, fix_A=fix_A)
                        self.assertEqual(Gs.shape, Gm.shape)
                        self.assertTrue(np.array_equal(Gs.toarray(), Gm))
                        self.assertTrue(np.array_equal(cs, cvec))
                        self.assertEqual(Es.shape, E.shape)
                        self.assertTrue(np.array_equal(Es.toarray(), E))
                        self.assertTrue(np.array_equal(rs, rhs))
                        info = S.shape_info(fam, e)
                        self.assertEqual(info["rows"], Gm.shape[0])
                        self.assertEqual(info["cols"], Gm.shape[1])
                        self.assertLessEqual(Gs.nnz, info["nnz_max"])

    def test_row_count_m64_matches_published(self):
        # 11,647 rows and 1,360 variables at M = 64, N = 40 (arm 22e-v1 log, PREREG-ARM22F.md)
        info = S.shape_info(Z.Family(64), Z.mesh(40))
        self.assertEqual(info["rows"], 11647)
        self.assertEqual(info["cols"], 1360)

    def test_row_norm1(self):
        fam = Z.Family(8)
        e = Z.mesh(5)
        Gm = fam.constraints(e)[0]
        Gs = S.constraints_sparse(fam, e)[0]
        n1 = S.row_norm1(Gs)
        self.assertEqual(n1.shape, (Gm.shape[0],))
        np.testing.assert_allclose(n1, np.abs(Gm).sum(axis=1), rtol=1e-14, atol=0.0)
        np.testing.assert_allclose(S.row_norm1(Gm), np.abs(Gm).sum(axis=1), rtol=0.0, atol=0.0)


class Reference(unittest.TestCase):
    def test_reference_rows_equal_dense(self):
        for M, sym in ((2, True), (3, False), (8, True)):
            fam = Z.Family(M, symmetric=sym)
            for N in (1, 4):
                e = Z.mesh(N)
                for l_fix, fix_A in OPTIONS:
                    with self.subTest(M=M, N=N, l_fix=l_fix, fix_A=fix_A):
                        Gm, cvec, E, rhs = fam.constraints(e, l_fix=l_fix, fix_A=fix_A)
                        ineq, cst, eq, rr = [], [], [], []
                        for kind, r, c in S.reference_rows(fam, e, l_fix=l_fix, fix_A=fix_A):
                            if kind == "ineq":
                                ineq.append(r)
                                cst.append(c)
                            else:
                                eq.append(r)
                                rr.append(c)
                        self.assertTrue(np.array_equal(np.array(ineq), Gm))
                        self.assertTrue(np.array_equal(np.array(cst), cvec))
                        self.assertTrue(np.array_equal(np.array(eq), E))
                        self.assertTrue(np.array_equal(np.array(rr), rhs))

    def test_streaming_compare_passes_and_detects(self):
        fam = Z.Family(4)
        e = Z.mesh(4)
        Gs, cs, Es, rs = S.constraints_sparse(fam, e)
        ok = S.compare_streaming(fam, e, Gs, cs, Es, rs)
        self.assertTrue(ok["pass"])
        self.assertEqual(ok["ineq_rows"], Gs.shape[0])
        bad = Gs.copy()
        bad.data[7] += 1.0
        res = S.compare_streaming(fam, e, bad, cs, Es, rs)
        self.assertFalse(res["pass"])
        self.assertEqual(res["bad_rows"], 1)
        cs2 = cs.copy()
        cs2[0] = 0.5
        self.assertFalse(S.compare_streaming(fam, e, Gs, cs2, Es, rs)["pass"])


class Kkt(unittest.TestCase):
    def test_gradient_in_equality_span_has_zero_residual(self):
        fam = Z.Family(4)
        e = Z.mesh(5)
        Y = np.zeros((fam.C + 1, 5))
        Y[0] = 1.0
        Y[1] = Z.L_HULL
        Gs, cs, Es, rs = S.constraints_sparse(fam, e)
        g = Es.T @ np.array([1.7])
        r, info = S.kkt_residual_sparse(g, Gs, cs, Es, Y.ravel())
        self.assertIsNotNone(r, info)
        self.assertLess(r, 1e-8)

    def test_residual_is_a_fraction(self):
        fam = Z.Family(4)
        e = Z.mesh(5)
        Y = np.zeros((fam.C + 1, 5))
        Y[0] = 1.0
        Y[1] = Z.L_HULL
        Gs, cs, Es, rs = S.constraints_sparse(fam, e)
        g = fam.J_grad(Y, e)[1].ravel()
        r, info = S.kkt_residual_sparse(g, Gs, cs, Es, Y.ravel())
        self.assertIsNotNone(r, info)
        self.assertGreaterEqual(r, 0.0)
        self.assertLessEqual(r, 1.0 + 1e-12)


if __name__ == "__main__":
    unittest.main()
