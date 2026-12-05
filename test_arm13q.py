#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13q_sweep.py (PREREG-ARM13Q.md). Pure Python. Run: python -m unittest -v test_arm13q

The profiles q0.0 and q0.5 must be the very same functions as arm 13p's c0 and c05 (exact equality of values and
of a small run); the admissibility check must accept the family and reject non-concave or too-small profiles.
Temporary files go through tempfile.TemporaryDirectory."""
import json
import math
import os
import tempfile
import unittest

import arm13p_path as P
import arm13q_sweep as Q

PI = math.pi
SMALL = {"nP": 8, "n_sub": 2, "nq": 40}


def elem():
    ts, As, _ = P.load_path(P.KEY_ELEM)
    return P.table_fn(ts, As)


class SameAsArm13p(unittest.TestCase):
    def test_profiles_equal_arm13p(self):
        A = elem()
        for mine, theirs in (("q0.0", "c0"), ("q0.5", "c05")):
            r1, r2 = Q.profile(mine, A), P.rho_fn(theirs, A)
            for i in range(401):
                t = i / 400.0
                self.assertEqual(r1(t), r2(t), msg="%s t=%s" % (mine, t))
        r1, r2 = Q.profile("q1.0", A), P.rho_fn("c1", A)
        for i in range(401):
            t = i / 400.0
            self.assertAlmostEqual(r1(t), r2(t), places=15)

    def test_small_run_equals_arm13p(self):
        A = elem()
        for mine, theirs in (("q0.0", "c0"), ("q0.5", "c05")):
            got = P.run_path(A, Q.profile(mine, A), 6, SMALL)
            ref = P.run_path(A, P.rho_fn(theirs, A), 6, SMALL)
            self.assertEqual(got["inradius"], ref["inradius"])
            self.assertEqual(got["two_d"], ref["two_d"])


class Family(unittest.TestCase):
    def test_names(self):
        n = Q.names()
        self.assertEqual(len(n), 20)
        self.assertEqual(len(set(n)), 20)
        self.assertEqual(n[0], "q0.0")
        self.assertEqual(n[5], "q0.5")
        self.assertEqual(n[10], "q1.0")
        self.assertIn("p1.5", n)
        self.assertIn("k0.55-0.85", n)

    def test_base_values(self):
        for name in Q.names():
            f = Q.base_fn(name)
            self.assertEqual(f(0.0), 1.0, msg=name)
            self.assertAlmostEqual(f(1.0), 0.0, places=14, msg=name)
        k = Q.base_fn("k0.4-0.7")
        self.assertAlmostEqual(k(0.7), 1.0 - 0.4 * 0.7, places=14)      # the two lines meet at T
        self.assertAlmostEqual(k(0.35), 1.0 - 0.4 * 0.35, places=14)
        self.assertAlmostEqual(k(0.85), (1.0 - 0.28) * 0.15 / 0.3, places=14)
        self.assertAlmostEqual(Q.base_fn("p1.5")(0.25), 1.0 - 0.125, places=14)
        self.assertAlmostEqual(Q.base_fn("q0.3")(0.5), 0.5 + 0.3 * 0.25, places=14)
        with self.assertRaises(ValueError):
            Q.base_fn("z1")
        with self.assertRaises(ValueError):
            Q.base_fn("k0.5-1.0")

    def test_admissibility_accepts_and_rejects(self):
        cone = P.cone_A
        ceiling = P.ceiling_A
        # on the ceiling path (cap sqrt(1 - t) >= 1 - t) the uncapped family members are admissible
        for name in ("q0.0", "q0.5", "p1.5", "k0.55-0.7"):
            a = Q.admissibility(Q.profile(name, ceiling), ceiling, 200)
            self.assertTrue(a["ok"], msg="%s %s" % (name, a))
        # on the cone (cap = 1 - t) everything collapses to 1 - t, still admissible
        a = Q.admissibility(Q.profile("q1.0", cone), cone, 200)
        self.assertTrue(a["ok"], msg=str(a))
        # a convex profile is rejected (below 1 - t and not concave)
        a = Q.admissibility(lambda t: (1.0 - t) ** 2, ceiling, 200)
        self.assertFalse(a["ok"])
        self.assertGreater(a["concavity_defect"], 0.0)
        self.assertLess(a["min_above_line"], 0.0)
        # a profile above the area cap is rejected
        a = Q.admissibility(lambda t: 1.0, cone, 200)
        self.assertFalse(a["ok"])
        self.assertGreater(a["max_area_excess"], 0.0)

    def test_family_on_elem_path_mostly_admissible(self):
        A = elem()
        adm = {n: Q.admissibility(Q.profile(n, A), A, 100)["ok"] for n in Q.names()}
        self.assertTrue(adm["q0.0"])
        self.assertTrue(adm["q0.5"])
        self.assertGreaterEqual(sum(adm.values()), 5)


class Summary(unittest.TestCase):
    def test_outcome_and_lowest(self):
        def fake(gain, inr=1.0):
            return {"gain": gain, "inradius": inr, "two_d": Q.REF_TWO_D_100, "all_finite": True}
        res = {"sweep": {"q0.0": fake(0.15, Q.REF_100["q0.0"]), "q0.5": fake(0.018, Q.REF_100["q0.5"]),
                         "q1.0": fake(0.15, Q.REF_100["q1.0"]), "q0.3": fake(0.009), "p1.5": fake(0.001)},
               "admissible": {"q0.0": {"ok": True}, "q0.5": {"ok": True}, "q1.0": {"ok": True},
                              "q0.3": {"ok": True}, "p1.5": {"ok": False}}}
        s = Q.summarise(res, False)
        self.assertTrue(s["gates_ok"])
        self.assertEqual(s["Gq_100_profile"], "q0.3")
        self.assertEqual(s["outcome"], "dead")
        self.assertEqual(s["lowest3"], ["q0.3", "q0.5", "q0.0"])
        self.assertIn("p1.5", s["inadmissible"])
        res["sweep"]["q0.3"] = fake(0.012)
        s = Q.summarise(res, False)
        self.assertEqual(s["outcome"], "capped")
        self.assertTrue(s["predictions"]["Q1_Gq_100_below_0_015"])
        res["sweep"]["q0.5"] = fake(0.018, 1.0)
        self.assertFalse(Q.summarise(res, False)["gates_ok"])

    def test_quick_main_writes_results(self):
        with tempfile.TemporaryDirectory(prefix="mv2-arm13q-test-") as tmp:
            self.assertEqual(Q.main(["arm13q_sweep.py", tmp, "quick"]), 0)
            with open(os.path.join(tmp, "arm13q_results.json")) as fh:
                res = json.load(fh)
            self.assertEqual(sorted(res["sweep"]), ["q0.0", "q0.5", "q1.0"])
            self.assertTrue(res["summary"]["quick"])
            for r in res["sweep"].values():
                self.assertNotIn("cells", r)
                self.assertGreaterEqual(r["gain"], 0.0)


if __name__ == "__main__":
    unittest.main()
