#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Control for arm 13c (PREREG-MATCHED-GRID.md): the published two-dimensional coupled programme
(COUPLED-BOUND.md, coupled_fine.dp_fast) on arm 13c's grids, N in {12, 16, ...} heights and M = 768 area cells.

Fetches the published files at a pinned commit, runs their tests, then the runs. Usage:
    python matched_grid.py OUT_DIR
"""
import json
import os
import subprocess
import sys
import time
import urllib.request

COMMIT = "4a824a472c866df22a77f82ea64b21045de01428"
BASE = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/%s/" % COMMIT
FILES = ["coupled_bound.py", "coupled_fine.py", "test_coupled_bound.py", "test_coupled_fine.py"]
RUNS = [("elem", 12), ("elem", 16), ("bogosel", 12), ("bogosel", 16), ("elem", 24), ("elem", 32), ("elem", 48)]
M = 768
ARM13C = {12: 1.1557203632764355, 16: 1.1845858357680663}   # GRADE-ARM13C.md floors


def fetch(dest):
    os.makedirs(dest, exist_ok=True)
    for name in FILES:
        with urllib.request.urlopen(BASE + name, timeout=120) as r:
            data = r.read()
        with open(os.path.join(dest, name), "wb") as fh:
            fh.write(data)
        print("FETCHED", name, len(data), flush=True)


def main(argv):
    out = argv[1] if len(argv) > 1 else "out"
    os.makedirs(out, exist_ok=True)
    code = os.path.join(out, "code")
    fetch(code)
    t = subprocess.run([sys.executable, "-m", "unittest", "-v", "test_coupled_fine", "test_coupled_bound"],
                       cwd=code, capture_output=True, text=True)
    with open(os.path.join(out, "unittest.txt"), "w") as fh:
        fh.write(t.stdout + t.stderr)
    tests_ok = t.returncode == 0
    print("TESTS ok=%s" % tests_ok, flush=True)
    sys.path.insert(0, code)
    import coupled_fine as cf

    res = {"study": "PREREG-MATCHED-GRID.md", "commit": COMMIT, "M": M, "tests_ok": tests_ok, "runs": []}
    cache = {}
    for kind, N in RUNS:
        t0 = time.time()
        r = cf.run_one(kind, N, M, cache)
        keep = {k: r[k] for k in ("U", "N", "M", "dp_value", "bound_lo", "checks", "ok", "known_paths",
                                  "path_rel_diff", "path_t", "path_a") if k in r}
        keep["seconds"] = round(time.time() - t0, 1)
        res["runs"].append(keep)
        print("RUN", kind, N, M, "bound_lo=%.9f" % r["bound_lo"], "dp=%.15f" % r["dp_value"], "ok=%s" % r["ok"],
              "s=%.1f" % keep["seconds"], flush=True)
        print("CHECK", kind, N, M, json.dumps(r["checks"]), flush=True)
        with open(os.path.join(out, "matched_grid_results.json"), "w") as fh:
            json.dump(res, fh, indent=1)
    val = {(r["U"], r["N"]): r["bound_lo"] for r in res["runs"]}
    e = [val[("elem", n)] for n in (12, 16, 24, 32, 48)]
    summ = {
        "K0_tests": tests_ok,
        "K1_all_checks": all(r["ok"] for r in res["runs"]),
        "elem": {str(n): val[("elem", n)] for n in (12, 16, 24, 32, 48)},
        "bogosel": {str(n): val[("bogosel", n)] for n in (12, 16)},
        "arm13c_minus_elem": {str(n): ARM13C[n] - val[("elem", n)] for n in (12, 16)},
        "PM1_elem12_within_0.02_of_13cA": abs(val[("elem", 12)] - ARM13C[12]) <= 0.02,
        "PM2_elem16_within_0.02_of_13cB": abs(val[("elem", 16)] - ARM13C[16]) <= 0.02,
        "PM3_13c_minus_elem_le_0.01_both": all(ARM13C[n] - val[("elem", n)] <= 0.01 for n in (12, 16)),
        "PM4_elem_increasing": all(e[i] < e[i + 1] for i in range(len(e) - 1)),
    }
    res["summary"] = summ
    with open(os.path.join(out, "matched_grid_results.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("SUMMARY " + json.dumps(summ), flush=True)
    return 0 if (summ["K0_tests"] and summ["K1_all_checks"]) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
