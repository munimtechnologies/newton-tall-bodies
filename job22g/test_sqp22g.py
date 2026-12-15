# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Unit tests for sqp22g.py (double embedding, predictions, its own tracker and checkpoint, and an end-to-end run of
the whole pipeline on a small family, M = 4 -> 16, including a resume from its checkpoint). sqp22f.py, zonoid20.py
and arm22a.py are downloaded by fetch22g.py first. Small families only (a few minutes at most)."""
import sqp22g as G  # first: sets the BLAS thread count before numpy loads

import json
import os
import tempfile
import unittest

import numpy as np

import sqp22f as S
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
    def test_reference_values(self):
        self.assertEqual(G.REF_22E_IT80, 2.140065113552)
        self.assertLess(S.RECORD_7G, G.P6_LEVEL)
        self.assertLess(G.P6_LEVEL, G.P5_LEVEL)
        self.assertLess(G.P5_LEVEL, G.REF_22E_IT80)
        self.assertLess(G.REF_22E_IT80, S.LZ)
        self.assertNotEqual(G.CKPT_NAME, S.CKPT_NAME)
        self.assertEqual(G.Tracker22g.every, 1)
        self.assertTrue(issubclass(G.Tracker22g, S.Tracker22f))

    def test_qp_settings_extended(self):
        self.assertIn(("max_threads", 2), G.S.QP_SETTINGS)
        self.assertIn(("tol_feas", 1e-11), G.S.QP_SETTINGS)

    def test_predictions(self):
        P = G.predictions(S.RECORD_7G - 1e-6, "converged", True)
        self.assertTrue(all(P.values()))
        P = G.predictions(2.13995, "deadline", True)
        self.assertEqual([k for k, v in P.items() if not v], ["P2_converged", "P6_at_most_2.13990", "P7_below_7g"])
        P = G.predictions(S.LZ, "stalled", False)
        self.assertFalse(any(P.values()))
        self.assertEqual(len(P), 7)


class Embedding(unittest.TestCase):
    def test_chain(self):
        self.assertEqual([f.M for f in G.doubling_chain(2, 16)], [2, 4, 8, 16])
        self.assertIsNone(G.doubling_chain(4, 12))
        self.assertIsNone(G.doubling_chain(8, 4))
        self.assertEqual([f.M for f in G.doubling_chain(32, 32)], [32])

    def test_double_embedding_keeps_the_body(self):
        N = 6
        e = Z.mesh(N)
        chain = G.doubling_chain(4, 16)
        Y = random_body(chain[0], N, 3)
        Ys = G.embed_chain(chain, Y)
        self.assertEqual([y.shape for y in Ys], [(f.C + 1, N) for f in chain])
        J0 = chain[0].J(Y, e)
        for f, y in zip(chain, Ys):
            self.assertAlmostEqual(f.J(y, e), J0, delta=1e-11)      # the G2 tolerance
        Yh = hull(chain[0], N, 0.45)
        s0 = chain[0].admissibility(Yh, e)
        for f, y in zip(chain, G.embed_chain(chain, Yh)):
            self.assertGreaterEqual(f.admissibility(y, e), S.TOL)
            self.assertAlmostEqual(f.admissibility(y, e), s0, delta=1e-9)

    def test_size_at_128(self):
        fam = Z.Family(128)
        self.assertEqual(fam.C + 1, 66)        # 66 x 40 = 2,640 slopes at N = 40


class EndToEnd(unittest.TestCase):
    def test_small_run_then_resume(self):
        N = 8
        e = Z.mesh(N)
        fam4 = Z.Family(4)
        Y = hull(fam4, N, 0.45)
        J = fam4.J(Y, e)
        saved = (G.Tracker22g.ckpt_path, G.Tracker22g.label)
        try:
            with tempfile.TemporaryDirectory(prefix="mv2-arm22g-test-") as d:
                res = os.path.join(d, "body.json")
                with open(res, "w") as f:
                    json.dump({"measure": {"M32_continue": {"M": 4, "mesh": e.tolist(), "slopes": Y.tolist(),
                                                            "J": J}}}, f)
                kw = dict(m_from=4, m_to=16, expected_J=J, n_levels=N, enforce_pins=False, kkt_margin_minutes=0.0)
                R = G.run(res, os.path.join(d, "out"), os.path.join(d, "ck"), 3.0, 1.0, **kw)
                self.assertTrue(R["gates"]["all_pass"], R["gates"])
                self.assertEqual(R["start"]["label"], "embedded")
                self.assertEqual([s["M"] for s in R["gates"]["G2_embed"]["steps"]], [8, 16])
                self.assertLess(R["summary"]["best_J"], J - 1e-6)
                self.assertEqual(len(R["pred"]), 7)
                self.assertIn("kkt_residual", R["summary"])
                self.assertTrue(os.path.exists(os.path.join(d, "out", "arm22g_results.json")))
                self.assertTrue(os.path.exists(os.path.join(d, "out", "body_M16_sqp.json")))
                ck = os.path.join(d, "ck", "checkpoint_M16_sqp.json")
                self.assertTrue(os.path.exists(ck))
                with open(os.path.join(d, "out", "arm22g_results.json")) as f:
                    self.assertEqual(json.load(f)["summary"]["best_J"], R["summary"]["best_J"])
                R2 = G.run(res, os.path.join(d, "out2"), os.path.join(d, "ck"), 3.0, 1.0, **kw)
                self.assertTrue(R2["gates"]["G5_resume"]["pass"], R2["gates"]["G5_resume"])
                self.assertLessEqual(R2["summary"]["best_J"], R["summary"]["best_J"] + 1e-15)
        finally:
            G.Tracker22g.ckpt_path, G.Tracker22g.label = saved

    def test_bad_start_value_fails_g1(self):
        N = 6
        e = Z.mesh(N)
        fam4 = Z.Family(4)
        Y = hull(fam4, N, 0.45)
        J = fam4.J(Y, e)
        with tempfile.TemporaryDirectory(prefix="mv2-arm22g-test-") as d:
            res = os.path.join(d, "body.json")
            with open(res, "w") as f:
                json.dump({"measure": {"M32_continue": {"M": 4, "mesh": e.tolist(), "slopes": Y.tolist(),
                                                        "J": J}}}, f)
            R = G.run(res, os.path.join(d, "out"), "", 1.0, 0.5, m_from=4, m_to=8, expected_J=J + 1e-9,
                      n_levels=N, enforce_pins=False)
            self.assertFalse(R["gates"]["all_pass"])
            self.assertFalse(R["gates"]["G1_reproduce"]["pass"])


if __name__ == "__main__":
    unittest.main()
