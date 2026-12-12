# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Tests of arm 7f's own glue (arm7f.py). The optimiser, evaluators and certificate are the unchanged
code of commit 710b81e and are tested by that commit's own test modules (gate G1)."""
import json
import os
import sys
import tempfile
import unittest
from fractions import Fraction

import arm7f as A


def good_state():
    return {"best_value": A.RECORD_VALUE, "best_params": [[0.5, 0.0, 0.1], [0.9, 0.2, 0.01]],
            "certify": {"lo": A.RECORD_LO, "hi": A.RECORD_HI}}


class Constants(unittest.TestCase):
    def test_record_interval(self):
        lo, hi = Fraction(A.RECORD_LO), Fraction(A.RECORD_HI)
        self.assertLess(lo, hi)
        self.assertLess(hi - lo, Fraction(1, 10 ** 38))
        # the optimiser's float value lies inside (or within float rounding of) the certified interval
        self.assertLess(abs(Fraction(A.RECORD_VALUE) - hi), Fraction(1, 10 ** 15))

    def test_prediction_range_below_record(self):
        self.assertLess(A.PRED_LO, A.PRED_HI)
        self.assertLess(A.PRED_HI, A.RECORD_VALUE)

    def test_levels(self):
        self.assertEqual(sorted(A.LEVELS), ["push7f-a", "push7f-b"])
        for name, levels in A.LEVELS.items():
            self.assertGreaterEqual(len(levels), 5)
            for eps, max_new, maxiter in levels:
                self.assertGreater(eps, 0.0)
                self.assertIsInstance(max_new, int)
                self.assertIsInstance(maxiter, int)
            eps_list = [lv[0] for lv in levels]
            self.assertEqual(eps_list, sorted(eps_list, reverse=True), name)
        self.assertLess(min(lv[0] for lv in A.LEVELS["push7f-a"]), 1e-6)
        self.assertEqual(A.POLISH, (None, 0, 6000))

    def test_specs(self):
        s = A.specs(270)
        self.assertEqual([x[0] for x in s], ["push7f-a", "push7f-b"])
        self.assertTrue(all(x[1] == A.SRC_NAME and x[3] == 270.0 for x in s))
        self.assertEqual(len(set(x[2] for x in s)), 2)


class StateAndSource(unittest.TestCase):
    def test_check_state_good(self):
        self.assertEqual(A.check_state(good_state()), [])

    def test_check_state_bad(self):
        st = good_state()
        st["best_value"] = 2.1398
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["certify"]["hi"] = "2.14"
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["best_params"] = [[1.0, 2.0]]
        self.assertEqual(len(A.check_state(st)), 1)
        self.assertEqual(A.check_state([]), ["state is not an object"])

    def test_make_src_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="arm7f-test-") as tmp:
            path = A.make_src(tmp, good_state())
            self.assertEqual(path, os.path.join(tmp, "newton-lz-v1", "runs", A.SRC_NAME + ".json"))
            with open(path) as fh:
                back = json.load(fh)
            self.assertEqual(back["best_params"], good_state()["best_params"])
            self.assertEqual(back["best_value"], A.RECORD_VALUE)


class Configure(unittest.TestCase):
    def test_configure_sets_values(self):
        with tempfile.TemporaryDirectory(prefix="arm7f-test-") as tmp:
            with open(os.path.join(tmp, "job_push.py"), "w") as fh:
                fh.write("BEST_SO_FAR = 0.0\nPRED_LO = 0.0\nPRED_HI = 0.0\nLEVELS7 = []\nPOLISH = None\n")
            with open(os.path.join(tmp, "job_push_resume.py"), "w") as fh:
                fh.write("RECORD_HI = '0'\n")
            saved = {k: sys.modules.pop(k) for k in ("job_push", "job_push_resume") if k in sys.modules}
            try:
                jp, jrs = A.configure(tmp, A.LEVELS["push7f-a"])
                self.assertEqual(jp.BEST_SO_FAR, A.RECORD_VALUE)
                self.assertEqual((jp.PRED_LO, jp.PRED_HI), (A.PRED_LO, A.PRED_HI))
                self.assertEqual(jp.LEVELS7, [tuple(x) for x in A.LEVELS["push7f-a"]])
                self.assertEqual(jp.POLISH, A.POLISH)
                self.assertEqual(jrs.RECORD_HI, A.RECORD_HI)
                jp2, _ = A.configure(tmp)          # no levels: the plan is left as it is
                self.assertEqual(jp2.LEVELS7, [tuple(x) for x in A.LEVELS["push7f-a"]])
            finally:
                for k in ("job_push", "job_push_resume"):
                    sys.modules.pop(k, None)
                sys.modules.update(saved)
                while tmp in sys.path:
                    sys.path.remove(tmp)


class Grading(unittest.TestCase):
    def test_gain_and_outcome(self):
        self.assertEqual(A.gain(A.RECORD_VALUE), 0.0)
        self.assertGreater(A.gain(A.RECORD_VALUE - 1e-6), 0.0)
        self.assertEqual(A.outcome(True, A.RECORD_VALUE - 2e-6), "record")
        self.assertEqual(A.outcome(False, A.RECORD_VALUE - 1e-9), "progress")
        self.assertEqual(A.outcome(False, A.RECORD_VALUE), "null")
        self.assertEqual(A.outcome(False, None), "null")


if __name__ == "__main__":
    unittest.main()
