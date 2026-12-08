#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Run plan arm17a (PREREG-ARM17A.md) of github.com/munimtechnologies/newton-tall-bodies at the current main commit.

Fetches the public runner run_from_repo.py from the same repository (main), adds the arm17a plan to its table in
memory (the runner file itself is not changed), and calls its main(): it downloads main, waits until the plan's
files are present, records the commit and file hashes, runs the unit tests (gate T0) and then ridge_shape.py.

Usage: python run_arm17a.py OUT_DIR
"""
import sys
import types
import urllib.request

URL = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/main/run_from_repo.py"

PLAN = {
    "need": ["PREREG-ARM17A.md", "NOTE-ARM17-RIDGE.md", "ridge_shape.py", "test_ridge_shape.py", "gap_anatomy.py",
             "results3/newton-lz-v1/runs/lz-free-s0.json"],
    "steps": [("unittest_ridge_shape.txt", ["-m", "unittest", "-v", "test_ridge_shape"], True),
              ("stdout.txt", ["ridge_shape.py", "{out}/arm17a_out"], False)],
}


def main(argv):
    if len(argv) < 2:
        print("usage: run_arm17a.py OUT_DIR")
        return 2
    req = urllib.request.Request(URL, headers={"User-Agent": "newton-tall-bodies-runner"})
    with urllib.request.urlopen(req, timeout=120) as r:
        src = r.read().decode()
    mod = types.ModuleType("run_from_repo")
    exec(compile(src, "run_from_repo.py", "exec"), mod.__dict__)
    mod.PLANS["arm17a"] = PLAN
    return mod.main(["run_from_repo.py", "arm17a", argv[1]])


if __name__ == "__main__":
    sys.exit(main(sys.argv))
