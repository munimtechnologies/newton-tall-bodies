# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""AMENDMENT-4.md: run crosscheck_amend2.py's own functions in stages, saving after each.

The amendment-2 regrade of the AMENDMENT-3 rerun reached its 90-minute limit before it wrote
anything, because crosscheck_amend2.main() saves only at the end. This driver calls the same
functions in the same order and builds the same "grading" block:

  run_suite("test_conefix"), run_suite("test_straddle"), apex_diagnosis(),
  conefix_part(conefix_json), straddle_part(straddle_json).

It changes no function, input or tolerance. In addition it
  * saves amend2_results.json (same layout as crosscheck_amend2.py) after every stage;
  * logs start / end / seconds of every cross-check and enclosure call to stdout, without
    values;
  * appends each such call's result to progress.jsonl, so a second timeout leaves a record.

Run it with the amendment-2 worktree on the import path, e.g.
  cd w-amend2 && PYTHONPATH=$PWD python /path/crosscheck_staged.py \
      --conefix-json C.json --straddle-json S.json --out-dir OUT
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import crosscheck_amend2 as cx
import conefix as cf
import job_conefix as jc
import job_straddle as js
import straddle as st

PROGRESS = None
COUNTER = {"n": 0}


def log(msg):
    print(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {msg}", flush=True)


def timed(name, fn):
    """Transparent wrapper: same arguments, same return value, same exceptions."""
    def wrapper(*a, **k):
        COUNTER["n"] += 1
        tag = f"{name}#{COUNTER['n']}"
        t0 = time.time()
        log(f"start {tag}")
        try:
            res = fn(*a, **k)
        except Exception as exc:
            secs = round(time.time() - t0, 1)
            log(f"error {tag} after {secs}s: {type(exc).__name__}")
            _progress({"call": tag, "seconds": secs, "error": f"{type(exc).__name__}: {exc}"})
            raise
        secs = round(time.time() - t0, 1)
        log(f"end {tag} {secs}s")
        _progress({"call": tag, "seconds": secs, "result": res})
        return res
    wrapper.__wrapped__ = fn
    return wrapper


def _progress(rec):
    if PROGRESS is None:
        return
    with open(PROGRESS, "a") as fh:
        fh.write(json.dumps(rec, default=str) + "\n")


def dump(path, obj):
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(path + ".tmp", path)


def main():
    global PROGRESS
    ap = argparse.ArgumentParser()
    ap.add_argument("--conefix-json", required=True)
    ap.add_argument("--straddle-json", default=None)
    ap.add_argument("--out-dir", default="out-amend4")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    PROGRESS = os.path.join(args.out_dir, "progress.jsonl")
    res_path = os.path.join(args.out_dir, "amend2_results.json")
    T0 = time.time()
    out = {"study": "newton-tall-bodies, AMENDMENT-2.md regrade of arms 3 and 4",
           "driver": "crosscheck_staged.py (AMENDMENT-4.md): same functions, staged saves",
           "crosscheck_amend2_file": os.path.abspath(cx.__file__),
           "torch": cx.torch_info(), "stages_done": []}
    dump(res_path, out)

    # 1. the amendment-2 test suites (C0', S0')
    out["tests"] = {}
    with open(os.path.join(args.out_dir, "unittest_amend2.txt"), "w") as fh:
        for name in ("test_conefix", "test_straddle"):
            t0 = time.time()
            log(f"start suite {name}")
            res = cx.run_suite(name)
            fh.write(f"===== {name} =====\n{res['log']}\n")
            fh.flush()
            res.pop("log")
            out["tests"][name] = res
            log(f"end suite {name} {round(time.time() - t0, 1)}s ran={res['ran']} ok_no_skips={res['ok_no_skips']}")
            out["stages_done"].append(name)
            dump(res_path, out)

    # 2. apex diagnosis
    log("start apex_diagnosis")
    out["apex_diagnosis"] = cx.safe(cx.apex_diagnosis)
    log("end apex_diagnosis")
    out["stages_done"].append("apex_diagnosis")
    dump(res_path, out)

    # time every expensive call from here on (after the tests, so they are not affected)
    jc.newton_hull_check = timed("newton_hull_check", jc.newton_hull_check)
    jc.verify_poly_check = timed("verify_poly_check", jc.verify_poly_check)
    js.cross_checks = timed("straddle_cross_checks", js.cross_checks)
    cf.interval_enclosure = timed("interval_enclosure", cf.interval_enclosure)
    st.interval_straddle = timed("interval_straddle", st.interval_straddle)

    # 3. arm 3 (C3', C1 reproduction)
    log("start conefix_part")
    out["conefix"] = cx.safe(cx.conefix_part, args.conefix_json)
    log("end conefix_part")
    out["stages_done"].append("conefix_part")
    dump(res_path, out)

    # 4. arm 4 (S3', S4', S2/S4 reproduction)
    if args.straddle_json and os.path.exists(args.straddle_json):
        log("start straddle_part")
        out["straddle"] = cx.safe(cx.straddle_part, args.straddle_json)
        log("end straddle_part")
        out["stages_done"].append("straddle_part")
        dump(res_path, out)

    # 5. the same grading block as crosscheck_amend2.main()
    g = {"C0_prime": "pass" if out["tests"]["test_conefix"]["ok_no_skips"] else "fail",
         "S0_prime": "pass" if out["tests"]["test_straddle"]["ok_no_skips"] else "fail",
         "C3_prime": out["conefix"].get("C3_prime", {}).get("verdict"),
         "S3_prime": out.get("straddle", {}).get("S3_prime", {}).get("verdict"),
         "S4_prime": out.get("straddle", {}).get("S4_prime", {}).get("verdict")}
    out["grading"] = g
    out["elapsed_s"] = round(time.time() - T0, 1)
    out["stages_done"].append("grading")
    dump(res_path, out)
    log("grading " + json.dumps(g))
    return 0


if __name__ == "__main__":
    sys.exit(main())
