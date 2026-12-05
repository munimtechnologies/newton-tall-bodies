#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Run plan arm14 (PREREG-ARM14.md) of github.com/munimtechnologies/newton-tall-bodies at the current main commit.

Fetches the public runner run_from_repo.py from the same repository (main), adds the arm14 plan to its table in
memory (the runner file itself is not changed), and calls its main(): it downloads main, waits until the plan's
files are present, records the commit and file hashes, runs the unit tests (gate K0) and then gap_anatomy.py.

Usage: python run_arm14.py OUT_DIR
"""
import sys
import types
import urllib.request

URL = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/main/run_from_repo.py"

PLAN = {
    "need": ["PREREG-ARM14.md", "gap_anatomy.py", "test_gap_anatomy.py",
             "results3/newton-lz-v1/runs/lz-free-s0.json"],
    "steps": [("unittest_gap_anatomy.txt", ["-m", "unittest", "-v", "test_gap_anatomy"], True),
              ("stdout.txt", ["gap_anatomy.py", "{out}/arm14_out"], False)],
}


def main(argv):
    if len(argv) < 2:
        print("usage: run_arm14.py OUT_DIR")
        return 2
    req = urllib.request.Request(URL, headers={"User-Agent": "newton-tall-bodies-runner"})
    with urllib.request.urlopen(req, timeout=120) as r:
        src = r.read().decode()
    mod = types.ModuleType("run_from_repo")
    exec(compile(src, "run_from_repo.py", "exec"), mod.__dict__)
    mod.PLANS["arm14"] = PLAN
    return mod.main(["run_from_repo.py", "arm14", argv[1]])


if __name__ == "__main__":
    sys.exit(main(sys.argv))
