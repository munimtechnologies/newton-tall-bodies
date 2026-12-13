# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Tests of arm 7g's own glue (arm7g.py) and of recert7f.py's import. The optimiser, evaluators and certificate
are the unchanged code of commit 710b81e and are tested by that commit's own test modules (gate G1)."""
import json
import os
import sys
import tempfile
import unittest
from fractions import Fraction

import arm7g as A

# the arm 7e record's certified upper end (results7e/certified_7e.json), copied from GRADE-ARM7E.md
RECORD_7E_HI = "2.139776100165341130259666306825138992455879904"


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

    def test_record_is_below_arm_7e(self):
        self.assertLess(Fraction(A.RECORD_HI), Fraction(RECORD_7E_HI) - Fraction(1, 10 ** 6))

    def test_prediction_range_below_record(self):
        self.assertLess(A.PRED_LO, A.PRED_HI)
        self.assertLess(A.PRED_HI, A.RECORD_VALUE)

    def test_levels(self):
        self.assertEqual(sorted(A.LEVELS), ["push7g-a", "push7g-b", "push7g-c"])
        for name, levels in A.LEVELS.items():
            self.assertGreaterEqual(len(levels), 6)
            for eps, max_new, maxiter in levels:
                self.assertGreater(eps, 0.0)
                self.assertIsInstance(max_new, int)
                self.assertIsInstance(maxiter, int)
            eps_list = [lv[0] for lv in levels]
            self.assertEqual(eps_list, sorted(eps_list, reverse=True), name)
        self.assertEqual(A.LEVELS["push7g-a"], A.PLAN7C)
        self.assertEqual(A.LEVELS["push7g-b"], A.PLAN7C)
        self.assertEqual(A.LEVELS["push7g-c"][1:], A.PLAN7C)
        self.assertEqual(A.POLISH, (None, 0, 6000))

    def test_specs(self):
        s = A.specs(300)
        self.assertEqual([x[0] for x in s], ["push7g-a", "push7g-b", "push7g-c"])
        self.assertTrue(all(x[1] == A.SRC_NAME and x[3] == 300.0 for x in s))
        self.assertEqual(len(set(x[2] for x in s)), 3)
        self.assertFalse({70, 71} & set(x[2] for x in s))   # arm 7f's seeds are not reused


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
        st["best_value"] = 2.1397761001653413          # the arm 7e body is not the start of this arm
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["certify"]["hi"] = RECORD_7E_HI
        self.assertEqual(len(A.check_state(st)), 1)
        st = good_state()
        st["best_params"] = [[1.0, 2.0]]
        self.assertEqual(len(A.check_state(st)), 1)
        self.assertEqual(A.check_state([]), ["state is not an object"])

    def test_make_src_round_trip(self):
        with tempfile.TemporaryDirectory(prefix="arm7g-test-") as tmp:
            path = A.make_src(tmp, good_state())
            self.assertEqual(path, os.path.join(tmp, "newton-lz-v1", "runs", A.SRC_NAME + ".json"))
            with open(path) as fh:
                back = json.load(fh)
            self.assertEqual(back["best_params"], good_state()["best_params"])
            self.assertEqual(back["best_value"], A.RECORD_VALUE)


class Configure(unittest.TestCase):
    def test_configure_sets_values(self):
        with tempfile.TemporaryDirectory(prefix="arm7g-test-") as tmp:
            with open(os.path.join(tmp, "job_push.py"), "w") as fh:
                fh.write("BEST_SO_FAR = 0.0\nPRED_LO = 0.0\nPRED_HI = 0.0\nLEVELS7 = []\nPOLISH = None\n")
            with open(os.path.join(tmp, "job_push_resume.py"), "w") as fh:
                fh.write("RECORD_HI = '0'\n")
            saved = {k: sys.modules.pop(k) for k in ("job_push", "job_push_resume") if k in sys.modules}
            try:
                jp, jrs = A.configure(tmp, A.LEVELS["push7g-c"])
                self.assertEqual(jp.BEST_SO_FAR, A.RECORD_VALUE)
                self.assertEqual((jp.PRED_LO, jp.PRED_HI), (A.PRED_LO, A.PRED_HI))
                self.assertEqual(jp.LEVELS7, [tuple(x) for x in A.LEVELS["push7g-c"]])
                self.assertEqual(jp.POLISH, A.POLISH)
                self.assertEqual(jrs.RECORD_HI, A.RECORD_HI)
                jp2, _ = A.configure(tmp)          # no levels: the plan is left as it is
                self.assertEqual(jp2.LEVELS7, [tuple(x) for x in A.LEVELS["push7g-c"]])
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


class Recert(unittest.TestCase):
    def test_recert_imports_and_uses_arm7g_constants(self):
        import recert7f as R
        self.assertIs(R.A, A)


if __name__ == "__main__":
    unittest.main()
