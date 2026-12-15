# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Tests of arm 7h's own glue (arm7h.py) and of recert7g.py's import. The optimiser, evaluators and certificate
are the unchanged code of commit 710b81e and are tested by that commit's own test modules (gate G1)."""
import json
import os
import sys
import tempfile
import unittest
from fractions import Fraction

import arm7h as A

# the arm 7f record's certified upper end, copied from results7f/certified_7f.json
RECORD_7F_HI = "2.139766050955856505142850671363823709770100705"
NAMES = ["push7h-a", "push7h-b", "push7h-c", "push7h-d"]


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

    def test_record_is_below_arm_7f(self):
        self.assertLess(Fraction(A.RECORD_HI), Fraction(RECORD_7F_HI) - Fraction(1, 10 ** 6))

    def test_prediction_range_below_record(self):
        self.assertLess(A.PRED_LO, A.PRED_HI)
        self.assertLess(A.PRED_HI, A.RECORD_VALUE)

    def test_levels(self):
        self.assertEqual(sorted(A.LEVELS), NAMES)
        self.assertEqual(sorted(A.POLISHES), NAMES)
        for name, levels in A.LEVELS.items():
            self.assertGreaterEqual(len(levels), 6)
            for eps, max_new, maxiter in levels:
                self.assertGreater(eps, 0.0)
                self.assertIsInstance(max_new, int)
                self.assertIsInstance(maxiter, int)
            eps_list = [lv[0] for lv in levels]
            self.assertEqual(eps_list, sorted(eps_list, reverse=True), name)
        self.assertEqual(A.LEVELS["push7h-a"], A.PLAN7C)
        self.assertEqual(A.LEVELS["push7h-d"], A.PLAN7C)
        self.assertEqual(A.LEVELS["push7h-b"], A.PLAN7G)
        self.assertEqual(A.LEVELS["push7h-c"], A.PLAN7G)
        self.assertEqual(A.PLAN7G[1:], A.PLAN7C)
        self.assertEqual(A.PLAN7G[0], (1e-4, 300, 3000))

    def test_polishes(self):
        self.assertEqual(A.POLISH_SHORT, (None, 0, 6000))
        self.assertEqual(A.POLISH_LONG, (None, 0, 18000))
        self.assertEqual(A.POLISHES["push7h-a"], A.POLISH_SHORT)
        self.assertEqual(A.POLISHES["push7h-b"], A.POLISH_SHORT)
        self.assertEqual(A.POLISHES["push7h-c"], A.POLISH_LONG)
        self.assertEqual(A.POLISHES["push7h-d"], A.POLISH_LONG)

    def test_specs(self):
        s = A.specs(300)
        self.assertEqual([x[0] for x in s], NAMES)
        self.assertTrue(all(x[1] == A.SRC_NAME and x[3] == 300.0 for x in s))
        self.assertEqual(len(set(x[2] for x in s)), 4)
        self.assertFalse({70, 71, 72, 73, 74} & set(x[2] for x in s))   # earlier arms' seeds are not reused


class Versions(unittest.TestCase):
    def test_check_versions(self):
        self.assertEqual(A.check_versions(dict(A.PINS)), [])
        v = dict(A.PINS)
        v["scipy"] = "1.14.1"
        self.assertEqual(A.check_versions(v), ["scipy"])
        self.assertEqual(A.check_versions({"error": "x"}), sorted(A.PINS))
        self.assertEqual(A.check_versions(None), sorted(A.PINS))


class StateAndSource(unittest.TestCase):
    def test_check_state_good(self):
        self.assertEqual(A.check_state(good_state()), [])

    def test_check_state_bad(self):
        st = good_state()
        st["best_value"] = 2.1397660509558563          # the arm 7f body is not the start of this arm
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["certify"]["hi"] = RECORD_7F_HI
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["best_params"] = [[1.0, 2.0]]
        self.assertEqual(len(A.check_state(st)), 1)
        self.assertEqual(A.check_state([]), ["state is not an object"])

    def test_make_src_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="arm7h-test-") as tmp:
            path = A.make_src(tmp, good_state())
            self.assertEqual(path, os.path.join(tmp, "newton-lz-v1", "runs", A.SRC_NAME + ".json"))
            with open(path) as fh:
                back = json.load(fh)
            self.assertEqual(back["best_params"], good_state()["best_params"])
            self.assertEqual(back["best_value"], A.RECORD_VALUE)


class Configure(unittest.TestCase):
    def test_configure_sets_values(self):
        with tempfile.TemporaryDirectory(prefix="arm7h-test-") as tmp:
            with open(os.path.join(tmp, "job_push.py"), "w") as fh:
                fh.write("BEST_SO_FAR = 0.0\nPRED_LO = 0.0\nPRED_HI = 0.0\nLEVELS7 = []\nPOLISH = None\n")
            with open(os.path.join(tmp, "job_push_resume.py"), "w") as fh:
                fh.write("RECORD_HI = '0'\n")
            saved = {k: sys.modules.pop(k) for k in ("job_push", "job_push_resume") if k in sys.modules}
            try:
                jp, jrs = A.configure(tmp, A.LEVELS["push7h-c"], A.POLISHES["push7h-c"])
                self.assertEqual(jp.BEST_SO_FAR, A.RECORD_VALUE)
                self.assertEqual((jp.PRED_LO, jp.PRED_HI), (A.PRED_LO, A.PRED_HI))
                self.assertEqual(jp.LEVELS7, [tuple(x) for x in A.LEVELS["push7h-c"]])
                self.assertEqual(jp.POLISH, A.POLISH_LONG)
                self.assertEqual(jrs.RECORD_HI, A.RECORD_HI)
                jp2, _ = A.configure(tmp, A.LEVELS["push7h-a"])      # no polish given: the short one
                self.assertEqual(jp2.POLISH, A.POLISH_SHORT)
                jp3, _ = A.configure(tmp)          # no levels: plan and polish are left as they are
                self.assertEqual(jp3.LEVELS7, [tuple(x) for x in A.LEVELS["push7h-a"]])
                self.assertEqual(jp3.POLISH, A.POLISH_SHORT)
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

    def test_polish_gain(self):
        h = [(0, 1e-4, 3.0, 10, 1.0), (1, 3e-5, 2.5, 11, 2.0), (2, None, 2.0, 9, 3.0)]
        self.assertEqual(A.polish_gain(h), 0.5)
        self.assertIsNone(A.polish_gain(h[:2]))          # stopped before the polish level
        self.assertIsNone(A.polish_gain(h[:1]))
        self.assertIsNone(A.polish_gain([]))

    def test_factor_means(self):
        b = {"push7h-a": 4.0, "push7h-b": 2.0, "push7h-c": 1.0, "push7h-d": 3.0}
        m = A.factor_means(b)
        self.assertEqual(m, {"plan7c": 3.5, "plan7g": 1.5, "polish_short": 3.0, "polish_long": 2.0})
        m = A.factor_means({"push7h-a": 4.0})
        self.assertEqual(m["plan7c"], 4.0)
        self.assertIsNone(m["plan7g"])
        self.assertIsNone(m["polish_long"])


class Recert(unittest.TestCase):
    def test_recert_imports_and_uses_arm7h_constants(self):
        import recert7g as R
        self.assertIs(R.A, A)


if __name__ == "__main__":
    unittest.main()
