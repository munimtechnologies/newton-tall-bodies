# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests of grade_run7d.py (AMENDMENT-12.md). Standard library only; no torch; nothing is skipped.

Each test builds a fake arm 7c code folder (its own job_push.py, job_push_resume.py and test modules)
and fake state files in a temporary folder, then runs grade_run7d.main on it.
"""
import json
import os
import tempfile
import textwrap
import unittest

import grade_run7d as g7

JOB_PUSH = textwrap.dedent('''
    def grade(tests, recs):
        g = {"Q0_tests": "pass" if (tests and tests.get("ok_no_skips")) else "fail"}
        g["runs"] = {r["name"]: {"verdict": "pass", "exact_value_str": r["hi"],
                                 "verify_poly_minus_exact": 0.0} for r in recs}
        return g
''')

JOB_PUSH_RESUME = textwrap.dedent('''
    import job_push as jp
    TEST_MODULES = {modules!r}
    def grade(tests, recs):
        g = jp.grade(tests, recs)
        g["certified"] = {{r["name"]: {{"verdict": "pass", "hi": r["hi"]}} for r in recs}}
        both = sorted(g["certified"])
        g["Q2_certified_record"] = "pass" if (g["Q0_tests"] == "pass" and both) else "fail"
        g["certified_record_runs"] = both
        return g
''')

TEST_MODS = {
    "test_fake_ok": textwrap.dedent('''
        import unittest
        class T(unittest.TestCase):
            def test_a(self):
                self.assertEqual(1 + 1, 2)
            def test_b(self):
                self.assertTrue(True)
    '''),
    "test_fake_skip": textwrap.dedent('''
        import unittest
        class T(unittest.TestCase):
            def test_a(self):
                self.assertEqual(1 + 1, 2)
            @unittest.skip("skipped on purpose")
            def test_b(self):
                pass
    '''),
    "test_fake_fail": textwrap.dedent('''
        import unittest
        class T(unittest.TestCase):
            def test_a(self):
                self.assertEqual(1 + 1, 3)
    '''),
    "test_fake_hang": textwrap.dedent('''
        import time
        import unittest
        class T(unittest.TestCase):
            def test_hangs(self):
                time.sleep(120)
    '''),
}


class Fake:
    def __init__(self, tc, modules, test_modules=None, states=True):
        self.tmp = tempfile.TemporaryDirectory(prefix="mv2-grade7d-test-")
        tc.addCleanup(self.tmp.cleanup)
        root = self.tmp.name
        self.code = os.path.join(root, "code")
        self.state = os.path.join(root, "state")
        self.out = os.path.join(root, "out")
        os.makedirs(self.code)
        os.makedirs(os.path.join(self.state, "runs"))
        with open(os.path.join(self.code, "job_push.py"), "w") as fh:
            fh.write(JOB_PUSH)
        with open(os.path.join(self.code, "job_push_resume.py"), "w") as fh:
            fh.write(JOB_PUSH_RESUME.format(modules=list(test_modules or modules)))
        for name, src in TEST_MODS.items():
            with open(os.path.join(self.code, name + ".py"), "w") as fh:
                fh.write(src)
        if states:
            for name, hi in (("push-s0", "2.5"), ("push-s1", "2.25")):
                with open(os.path.join(self.state, "runs", name + ".json"), "w") as fh:
                    json.dump({"name": name, "hi": hi}, fh)
        self.modules = modules

    def run(self, minutes=5.0, dump=0.0, commit=""):
        rc = g7.main(["--code-dir", self.code, "--state-dir", self.state, "--out-dir", self.out,
                      "--module-minutes", str(minutes), "--dump-minutes", str(dump),
                      "--expected-commit", commit, "--modules", ",".join(self.modules)])
        with open(os.path.join(self.out, "grade7d.json")) as fh:
            return rc, json.load(fh)


class Flow(unittest.TestCase):
    def test_passing_modules_grade_and_claim(self):
        f = Fake(self, ["test_fake_ok"])
        rc, out = f.run()
        self.assertEqual(rc, 0)
        self.assertTrue(out["tests"]["ok_no_skips"])
        self.assertEqual(out["tests"]["ran"], 2)
        self.assertEqual(out["grading"]["Q0_tests"], "pass")
        self.assertEqual(out["grading"]["Q2_certified_record"], "pass")
        self.assertEqual(out["verdict"], {"record_claimed": True, "run": "push-s1", "hi": "2.25"})
        self.assertEqual(sorted(out["state_sha256"]), ["push-s0", "push-s1"])
        # the test module and the grader were imported from the code folder
        p = out["tests"]["modules"][0]["summary"]["paths"]["test_fake_ok"]
        self.assertEqual(os.path.realpath(os.path.dirname(p)), os.path.realpath(f.code))
        self.assertEqual(os.path.realpath(os.path.dirname(out["grader_paths"]["job_push_resume"])),
                         os.path.realpath(f.code))
        self.assertTrue(os.path.exists(os.path.join(f.out, "unittest_test_fake_ok.txt")))

    def test_skip_fails_q0(self):
        f = Fake(self, ["test_fake_ok", "test_fake_skip"])
        rc, out = f.run()
        self.assertEqual(rc, 0)
        self.assertFalse(out["tests"]["ok_no_skips"])
        self.assertEqual(out["tests"]["skipped"], 1)
        self.assertEqual(out["grading"]["Q2_certified_record"], "fail")
        self.assertFalse(out["verdict"]["record_claimed"])

    def test_failure_fails_q0(self):
        f = Fake(self, ["test_fake_fail", "test_fake_ok"])
        rc, out = f.run()
        self.assertEqual(rc, 0)
        mods = out["tests"]["modules"]
        self.assertFalse(mods[0]["passed"])
        self.assertTrue(mods[1]["passed"])          # later modules still run
        self.assertEqual(out["tests"]["failures"], 1)
        self.assertFalse(out["verdict"]["record_claimed"])

    def test_hang_is_killed_and_located(self):
        f = Fake(self, ["test_fake_ok", "test_fake_hang"])
        rc, out = f.run(minutes=0.1, dump=1.0 / 60.0)    # 6 s limit, a stack every second
        self.assertEqual(rc, 0)
        mods = out["tests"]["modules"]
        self.assertTrue(mods[0]["passed"])
        self.assertTrue(mods[1]["timed_out"])
        self.assertFalse(mods[1]["passed"])
        self.assertLess(mods[1]["seconds"], 60.0)
        self.assertEqual(out["tests"]["timed_out"], ["test_fake_hang"])
        with open(os.path.join(f.out, "stderr_test_fake_hang.txt")) as fh:
            err = fh.read()
        self.assertIn("Timeout (", err)
        self.assertIn("test_hangs", err)
        self.assertIn("test_hangs", mods[1]["stdout_tail"][-1])
        self.assertFalse(out["tests"]["ok_no_skips"])
        self.assertFalse(out["verdict"]["record_claimed"])

    def test_module_list_must_match_test_modules(self):
        f = Fake(self, ["test_fake_ok"], test_modules=["test_fake_ok", "test_fake_skip"])
        rc, out = f.run()
        self.assertEqual(rc, 0)
        self.assertTrue(out["tests"]["modules"][0]["passed"])
        self.assertFalse(out["tests"]["module_list_matches_test_modules"])
        self.assertFalse(out["tests"]["ok_no_skips"])
        self.assertFalse(out["verdict"]["record_claimed"])

    def test_missing_state_stops(self):
        f = Fake(self, ["test_fake_ok"], states=False)
        rc, out = f.run()
        self.assertEqual(rc, 5)
        self.assertEqual(out["stopped"], "state files")
        self.assertNotIn("tests", out)

    def test_wrong_commit_stops(self):
        f = Fake(self, ["test_fake_ok"])
        rc, out = f.run(commit="0" * 40)            # the fake folder is not a git checkout
        self.assertEqual(rc, 4)
        self.assertNotIn("tests", out)
        self.assertFalse(os.path.exists(os.path.join(f.out, "unittest_test_fake_ok.txt")))


class Helpers(unittest.TestCase):
    def test_parse_module_line(self):
        text = 'x\nMODULE {"ok": false}\nMODULE {"ok": true, "ran": 3}\ntrailer\n'
        self.assertEqual(g7.parse_module_line(text), {"ok": True, "ran": 3})
        self.assertIsNone(g7.parse_module_line("no summary here\n"))
        self.assertIsNone(g7.parse_module_line("MODULE {broken\n"))

    def test_code_first_path(self):
        with tempfile.TemporaryDirectory(prefix="mv2-grade7d-test-") as d:
            p = g7.code_first_path(d)
            self.assertEqual(p[0], os.path.abspath(d))
            self.assertNotIn(g7.HERE, [os.path.abspath(x) for x in p[1:]])
            self.assertNotIn("", p)

    def test_prereg_constants(self):
        self.assertEqual(g7.PREREG_MODULES,
                         ["test_exact_hull", "test_push", "test_push_resume", "test_certify"])
        self.assertEqual(g7.ARM7C_COMMIT, "710b81e24d05925d3955ba67a1802b6a70c10f94")
        self.assertEqual(g7.RUN_NAMES, ["push-s0", "push-s1"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
