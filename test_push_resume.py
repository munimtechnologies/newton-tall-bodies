# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests of the resumable arm-7 runner (job_push_resume.py, AMENDMENT-8.md). numpy only, no torch:
a deterministic fake problem stands in for job_lz.LZProblem, and a BaseException stands in for a
reboot (it bypasses every `except Exception`, as a killed process does)."""
import json
import os
import tempfile
import unittest
from fractions import Fraction

import numpy as np

import job_push as jp
import job_push_resume as jr


class SimulatedCrash(BaseException):
    pass


class FakeProblem:
    """refine draws from the rng it is given; optimise is a deterministic contraction."""

    def __init__(self, crash_at=None):
        self.calls = 0
        self.crash_at = crash_at
        self.n_eval = 0
        self.n_fail = 0

    def value(self, params):
        p = np.asarray(params, dtype=float)
        self.n_eval += 1
        return 2.14 + 1e-6 * float(np.sum(p[:, 2] ** 2)) - 1e-7 * len(p)

    def refine(self, params, eps, max_new, rng):
        new = rng.random((2, 3)) * np.array([0.9, 0.0, 0.5])
        return np.vstack([np.asarray(params, dtype=float), new])

    def optimise(self, params, maxiter, time_limit):
        self.calls += 1
        if self.crash_at is not None and self.calls == self.crash_at:
            raise SimulatedCrash()
        p = np.asarray(params, dtype=float).copy()
        p[:, 2] *= 0.99
        return p, None

    def active(self, params):
        return params


class Clock:
    def __init__(self, step=1.0):
        self.t = 0.0
        self.step = step

    def __call__(self):
        self.t += self.step
        return self.t


class Evals:
    def __init__(self):
        self.calls = {"verify": 0, "exact": 0, "certify": 0}

    def table(self):
        def verify(prob, params):
            self.calls["verify"] += 1
            return {"value_fine_quadrature": 2.1397, "independent_check": {"value": 2.1397}}

        def exact(best_params):
            self.calls["exact"] += 1
            return {"value_float": 2.1397, "value_str": "2.1397", "precision_diff_float": 1e-60,
                    "same_structure": True, "max_support_violation": "1e-17", "max_height": 1.0,
                    "max_radius": 0.99}

        def certify(best_params):
            self.calls["certify"] += 1
            return {"lo": "2.1396999", "hi": "2.1397001", "width": 2e-7, "max_height_le_1": True}

        return {"verify": verify, "exact": exact, "certify": certify}


def make_results3(root):
    d = os.path.join(root, "newton-lz-v1", "runs")
    os.makedirs(d)
    pts = [[0.5, 0.0, 1.0], [0.7, 0.0, 0.6], [0.8, 0.3, 0.4]]
    with open(os.path.join(d, "lz-free-s0.json"), "w") as fh:
        json.dump({"best_params": pts, "best_value": 2.1398}, fh)
    return root


SPEC = ("push-s0", "lz-free-s0", 0, 330)


class Resume(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.r3 = make_results3(os.path.join(self.tmp.name, "r3"))

    def tearDown(self):
        self.tmp.cleanup()

    def run_once(self, out, crash_at=None, ev=None, clock=None, spec=SPEC):
        ev = ev or Evals()
        prob = FakeProblem(crash_at)
        rec = jr.run_resumable(spec, self.r3, out, 1.0, problem_factory=lambda: prob,
                               evaluators=ev.table(), clock=clock or Clock())
        return rec, prob, ev

    def test_resumed_run_equals_uninterrupted(self):
        a_out = os.path.join(self.tmp.name, "a")
        b_out = os.path.join(self.tmp.name, "b")
        a, _, _ = self.run_once(a_out)
        with self.assertRaises(SimulatedCrash):
            self.run_once(b_out, crash_at=3)          # dies inside level 2
        mid = jr.load(os.path.join(b_out, "runs", "push-s0.json"))
        self.assertEqual(mid["next_level"], 2)
        self.assertEqual(len(mid["history"]), 2)
        b, _, _ = self.run_once(b_out)
        self.assertEqual(a["status"], "ok")
        self.assertEqual(b["status"], "ok")
        self.assertEqual([h["value"] for h in a["history"]], [h["value"] for h in b["history"]])
        self.assertEqual(a["best_params"], b["best_params"])
        self.assertEqual(a["best_value"], b["best_value"])
        self.assertEqual(len(a["history"]), len(jp.LEVELS7) + 1)
        self.assertEqual(len(b["sessions"]), 2)
        self.assertTrue(b["sessions"][1]["resumed"])
        self.assertEqual(b["sessions"][1]["at_level"], 2)
        self.assertEqual([h["session"] for h in b["history"]], [0, 0] + [1] * (len(jp.LEVELS7) - 1))

    def test_finished_run_is_not_redone(self):
        out = os.path.join(self.tmp.name, "c")
        ev = Evals()
        first, _, _ = self.run_once(out, ev=ev)
        again, prob, _ = self.run_once(out, ev=ev)
        self.assertEqual(prob.calls, 0)
        self.assertEqual(ev.calls, {"verify": 1, "exact": 1, "certify": 1})
        self.assertEqual(first["best_params"], again["best_params"])

    def test_crash_during_evaluation_runs_only_the_missing_ones(self):
        out = os.path.join(self.tmp.name, "d")
        ev = Evals()
        table = ev.table()

        def dying_exact(best_params):
            raise SimulatedCrash()

        prob = FakeProblem()
        with self.assertRaises(SimulatedCrash):
            jr.run_resumable(SPEC, self.r3, out, 1.0, problem_factory=lambda: prob,
                             evaluators=dict(table, exact=dying_exact), clock=Clock())
        rec, prob2, _ = self.run_once(out, ev=ev)
        self.assertEqual(prob2.calls, 0)
        self.assertEqual(ev.calls, {"verify": 1, "exact": 1, "certify": 1})
        self.assertEqual(rec["status"], "ok")

    def test_evaluation_error_is_recorded_not_retried(self):
        out = os.path.join(self.tmp.name, "e")
        ev = Evals()
        table = ev.table()

        def bad_certify(best_params):
            raise ValueError("boom")

        prob = FakeProblem()
        rec = jr.run_resumable(SPEC, self.r3, out, 1.0, problem_factory=lambda: prob,
                               evaluators=dict(table, certify=bad_certify), clock=Clock())
        self.assertIn("boom", rec["certify"]["error"])
        rec2, _, _ = self.run_once(out, ev=ev)
        self.assertIn("boom", rec2["certify"]["error"])
        self.assertEqual(ev.calls["certify"], 0)
        self.assertEqual(jr.judge_certified(rec2)["verdict"], "fail")

    def test_budget_is_summed_over_sessions(self):
        spec = ("push-s0", "lz-free-s0", 0, 1)        # 60 s budget; each level uses 20 s here
        a, _, _ = self.run_once(os.path.join(self.tmp.name, "f"), clock=Clock(10.0), spec=spec)
        out = os.path.join(self.tmp.name, "g")
        with self.assertRaises(SimulatedCrash):
            self.run_once(out, crash_at=2, clock=Clock(10.0), spec=spec)
        b, _, _ = self.run_once(out, clock=Clock(10.0), spec=spec)
        self.assertEqual(len(a["history"]), 2)
        self.assertEqual(len(b["history"]), 2)
        self.assertAlmostEqual(b["used_s"], 40.0)
        self.assertTrue(b["opt_done"])

    def test_unreadable_state_is_never_overwritten(self):
        out = os.path.join(self.tmp.name, "h")
        os.makedirs(os.path.join(out, "runs"))
        p = os.path.join(out, "runs", "push-s0.json")
        with open(p, "w") as fh:
            fh.write("{not json")
        with self.assertRaises(jr.StateError):
            self.run_once(out)
        with open(p) as fh:
            self.assertEqual(fh.read(), "{not json")
        with open(p, "w") as fh:
            json.dump({"state_version": 0, "name": "push-s0"}, fh)
        with self.assertRaises(jr.StateError):
            self.run_once(out)

    def test_rng_state_survives_json(self):
        rng = np.random.default_rng(5)
        rng.random(7)
        path = os.path.join(self.tmp.name, "rng.json")
        jr.dump(path, {"s": rng.bit_generator.state})
        r2 = np.random.default_rng(0)
        r2.bit_generator.state = jr.load(path)["s"]
        self.assertTrue(np.array_equal(rng.random(5), r2.random(5)))


OK_TESTS = {"ran": 30, "failures": 0, "errors": 0, "skipped": 0, "ok_no_skips": True}


def graded_run(name, exact, hi, max_h=True):
    return {"name": name, "status": "ok",
            "verification": {"value_fine_quadrature": exact, "independent_check": {"value": exact}},
            "exact": {"value_float": exact, "value_str": repr(exact), "precision_diff_float": 1e-60,
                      "same_structure": True, "max_support_violation": "1e-17", "max_height": 1.0,
                      "max_radius": 0.99},
            "certify": {"lo": hi, "hi": hi, "width": 0.0, "max_height_le_1": max_h}}


class Grading(unittest.TestCase):
    def test_constants(self):
        self.assertAlmostEqual(float(jr.RECORD_HI), jp.BEST_SO_FAR, delta=1e-15)
        self.assertLess(Fraction(jr.RECORD_HI), Fraction("2.140225047120"))
        self.assertEqual(Fraction(jr.CERT_MARGIN), Fraction(1, 10 ** 6))
        self.assertEqual(jr.TEST_MODULES[:2], ["test_exact_hull", "test_push"])

    def test_certificate_margin(self):
        bar = Fraction(jr.RECORD_HI) - Fraction(jr.CERT_MARGIN)
        self.assertEqual(jr.judge_certified({"certify": {"lo": "2", "hi": "2.1397", "max_height_le_1": True}})
                         ["verdict"], "pass")
        exactly = {"certify": {"lo": "2", "hi": format_fraction(bar), "max_height_le_1": True}}
        self.assertEqual(jr.judge_certified(exactly)["verdict"], "pass")
        above = {"certify": {"lo": "2", "hi": format_fraction(bar + Fraction(1, 10 ** 40)),
                             "max_height_le_1": True}}
        self.assertEqual(jr.judge_certified(above)["verdict"], "fail")
        self.assertEqual(jr.judge_certified({"certify": {"lo": "2", "hi": jr.RECORD_HI,
                                                         "max_height_le_1": True}})["verdict"], "fail")
        self.assertEqual(jr.judge_certified({"certify": {"lo": "2", "hi": "2.1397",
                                                         "max_height_le_1": False}})["verdict"], "fail")
        self.assertEqual(jr.judge_certified({})["verdict"], "fail")

    def test_q2_needs_tests_checks_and_certificate(self):
        v = jp.BEST_SO_FAR - 2e-5
        good = graded_run("push-s0", v, "2.13978")
        g = jr.grade(OK_TESTS, [good])
        self.assertEqual(g["Q1_record"], "pass")
        self.assertEqual(g["Q2_certified_record"], "pass")
        self.assertEqual(g["certified_record_runs"], ["push-s0"])
        uncert = graded_run("push-s0", v, jr.RECORD_HI)
        self.assertEqual(jr.grade(OK_TESTS, [uncert])["Q2_certified_record"], "fail")
        self.assertEqual(jr.grade(None, [good])["Q2_certified_record"], "fail")
        weak = graded_run("push-s0", jp.BEST_SO_FAR - 5e-7, "2.13978")   # certificate fine, Q1 margin not
        self.assertEqual(jr.grade(OK_TESTS, [weak])["Q2_certified_record"], "fail")
        g2 = jr.grade(OK_TESTS, [uncert, dict(graded_run("push-s1", v, "2.13978"))])
        self.assertEqual(g2["certified_record_runs"], ["push-s1"])
        self.assertEqual(g2["Q2_certified_record"], "pass")


def format_fraction(q, digits=60):
    """Exact decimal string of q when q has a terminating expansion within `digits` places."""
    s = q * 10 ** digits
    if s.denominator != 1:
        raise ValueError("not a terminating decimal")
    n = s.numerator
    st = str(n).rjust(digits + 1, "0")
    return st[:-digits] + "." + st[-digits:]


if __name__ == "__main__":
    unittest.main(verbosity=2)
