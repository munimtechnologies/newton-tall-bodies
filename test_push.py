# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests of the arm-7 grading logic (job_push.py, AMENDMENT-6.md). No torch needed."""
import unittest

import job_push as jp


def fake_run(name, exact, vp, prec=1e-58, support="1e-17", same=True, h=1.0, r=0.97):
    return {"name": name, "status": "ok",
            "verification": {"value_fine_quadrature": exact + 1e-14,
                             "independent_check": {"value": vp}},
            "exact": {"value_float": exact, "value_str": repr(exact), "precision_diff_float": prec,
                      "same_structure": same, "max_support_violation": support,
                      "max_height": h, "max_radius": r}}


OK_TESTS = {"ran": 12, "failures": 0, "errors": 0, "skipped": 0, "ok_no_skips": True}


class Grading(unittest.TestCase):
    def test_record_passes(self):
        v = jp.BEST_SO_FAR - 2e-5
        g = jp.grade(OK_TESTS, [fake_run("push-s0", v, v + 1e-12)])
        self.assertEqual(g["Q1_record"], "pass")
        self.assertEqual(g["record_run"], "push-s0")
        self.assertEqual(g["P7_prediction_2.13976_to_2.13979"], "correct")

    def test_margin_is_strict_enough(self):
        v = jp.BEST_SO_FAR - 5e-7            # better, but by less than 1e-6
        g = jp.grade(OK_TESTS, [fake_run("push-s0", v, v)])
        self.assertEqual(g["Q1_record"], "fail")
        self.assertEqual(g["P7_prediction_2.13976_to_2.13979"], "wrong")

    def test_each_check_can_fail(self):
        v = jp.BEST_SO_FAR - 2e-5
        bad = [fake_run("a", v, v + 2e-7), fake_run("b", v, v, prec=1e-40), fake_run("c", v, v, same=False),
               fake_run("d", v, v, support="2e-12"), fake_run("e", v, v, h=1.0000001), fake_run("f", v, v, r=1.0)]
        for rec in bad:
            self.assertEqual(jp.judge_run(rec)["verdict"], "fail", msg=rec["name"])

    def test_tests_gate(self):
        v = jp.BEST_SO_FAR - 2e-5
        bad_tests = dict(OK_TESTS, errors=1, ok_no_skips=False)
        self.assertEqual(jp.grade(bad_tests, [fake_run("x", v, v)])["Q1_record"], "fail")
        self.assertEqual(jp.grade(None, [fake_run("x", v, v)])["Q1_record"], "fail")

    def test_missing_evaluation(self):
        rec = {"name": "x", "status": "ok", "exact": {"error": "ExactHullError: boom"}, "verification": {}}
        j = jp.judge_run(rec)
        self.assertEqual(j["verdict"], "fail")
        self.assertIn("boom", j["exact_error"])
        g = jp.grade(OK_TESTS, [rec, {"name": "y", "status": "error"}])
        self.assertEqual(g["Q1_record"], "fail")
        self.assertIsNone(g["best_exact_value"])

    def test_best_of_two(self):
        v1, v2 = jp.BEST_SO_FAR - 2e-5, jp.BEST_SO_FAR - 3e-5
        g = jp.grade(OK_TESTS, [fake_run("push-s0", v1, v1), fake_run("push-s1", v2, v2)])
        self.assertEqual(g["record_run"], "push-s1")
        self.assertAlmostEqual(g["best_exact_value"], v2, places=15)


class Plan(unittest.TestCase):
    def test_constants(self):
        self.assertLess(jp.BEST_SO_FAR, jp.LZ)
        self.assertAlmostEqual(jp.LZ - jp.BEST_SO_FAR, 4.21594767024e-4, places=12)
        self.assertLess(jp.PRED_LO, jp.PRED_HI)
        self.assertLess(jp.PRED_HI, jp.BEST_SO_FAR)

    def test_levels(self):
        eps = [e for e, _, _ in jp.LEVELS7]
        self.assertEqual(eps, sorted(eps, reverse=True))
        self.assertTrue(all(e > 0 and n > 0 and it > 0 for e, n, it in jp.LEVELS7))
        self.assertIsNone(jp.POLISH[0])
        self.assertEqual([s[1] for s in jp.SPECS], ["lz-free-s0", "lz-free-s1"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
