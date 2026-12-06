#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Run arm 16a (PREREG-ARM16A.md) at the repo's current main commit: a shim that adds plan 'arm16a' to
run_from_repo.py (which must sit next to this file) and calls it. Usage: python run_arm16a.py OUT_DIR"""
import sys

import run_from_repo as R

NEED = ["PREREG-ARM16A.md", "NOTE-ARM16-MOMENT-STATE.md", "arm16a_moment_path.py", "test_arm16a.py"] + R.P13_NEED
R.PLANS["arm16a"] = {
    "need": NEED,
    "steps": [("unittest_arm16a.txt", ["-m", "unittest", "-v", "test_arm16a"], True),
              ("stdout.txt", ["arm16a_moment_path.py", "{out}/arm16a_out"], False)]}

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("usage: run_arm16a.py OUT_DIR")
        sys.exit(2)
    sys.exit(R.main(["run_from_repo.py", "arm16a", sys.argv[1]]))
