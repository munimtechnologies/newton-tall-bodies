# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 6 (AMENDMENT-5.md): exact-rim, 60/90-digit re-evaluation of the record bodies of arms 1
and 2 and of the arm-3 chains that newton_hull could not build.

Usage: python job_exact.py --results3 R3 --out-dir OUT
  R3 = the run-3 results folder (newton-lz-v1/, newton-tall-v1/, newton-conefix-v2/).
Writes OUT/exact_results.json after every stage and OUT/unittest_exact.txt.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import time
import traceback
import unittest

LZ = 2.140225047120
RECORD_MARGIN = 1e-6
VALUE_TOL = 1e-11        # exact-rim value vs the stored double-precision value
CHAIN_TOL = 1e-12        # exact-rim change vs the 50-digit closed form (arm 3)
PREC_TOL = 1e-45         # 60-digit vs 90-digit value
SUPPORT_TOL = 1e-12

ARM2_RUNS = ["lz-free-s0", "lz-free-s1"]
ARM1_RUNS = ["jinf-k2-s2", "jinf-k2-s0", "jinf-k1-s0"]
ARM3_N = [1, 4, 16, 64]


def dump(path, obj):
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(path + ".tmp", path)


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_exact_hull"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest_exact.txt"), "w") as fh:
        fh.write(buf.getvalue())
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok_no_skips": bool(res.wasSuccessful() and not res.skipped)}


def body_check(rec, k):
    import exact_hull as eh
    pts = eh.dihedral_images(rec["best_params"], k)
    t0 = time.time()
    r = eh.evaluate_twice(pts)
    stored = float(rec["best_value"])
    ex = r["value_float"]
    out = dict(r)
    out.update({"stored_value": stored, "exact_minus_stored": ex - stored,
                "seconds": round(time.time() - t0, 1)})
    out["checks"] = {
        "agrees_with_stored": abs(ex - stored) <= VALUE_TOL,
        "precision": r["precision_diff_float"] < PREC_TOL and r["same_structure"],
        "support": float(r["max_support_violation"]) <= SUPPORT_TOL,
        "admissible": r["max_height"] <= 1.0 and r["max_radius"] < 1.0,
        "below_lz_by_1e-6": ex <= LZ - RECORD_MARGIN,
    }
    out["verdict"] = "pass" if all(out["checks"].values()) else "fail"
    return out


def safe(fn, *a):
    try:
        return fn(*a)
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc(), "verdict": "fail"}


def chain_check(rec):
    import mpmath
    import conefix as cf
    import exact_hull as eh
    a = cf.A_LZ
    base = eh.evaluate([(a, 0.0, 1.0)])
    body = eh.evaluate([(a, 0.0, 1.0)] + cf.chain_points(rec["t"], rec["s"]))
    with mpmath.workdps(60):
        change = body["value"] - base["value"]
        closed = mpmath.mpf(cf.mp_value(rec["t"], rec["s"]))
        diff = change - closed
    return {"n": rec["n"], "exact_change": mpmath.nstr(change, 30), "closed_form": mpmath.nstr(closed, 30),
            "diff": float(diff), "max_support_violation": body["max_support_violation"],
            "n_t3": body["n_t3"], "n_t3_dropped": body["n_t3_dropped"], "n_t2": body["n_t2"],
            "verdict": "pass" if abs(float(diff)) <= CHAIN_TOL else "fail"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results3", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, "exact_results.json")
    T0 = time.time()
    out = {"study": "newton-tall-bodies arm 6, pre-registered in AMENDMENT-5.md",
           "tolerances": {"value": VALUE_TOL, "chain": CHAIN_TOL, "precision": PREC_TOL,
                          "support": SUPPORT_TOL, "record_margin": RECORD_MARGIN, "J_LZ": LZ}}
    out["E0_tests"] = run_tests(args.out_dir)
    dump(path, out)
    print("E0", out["E0_tests"], flush=True)

    out["bodies"] = {}
    for arm, folder, names in (("arm2", "newton-lz-v1", ARM2_RUNS), ("arm1", "newton-tall-v1", ARM1_RUNS)):
        for name in names:
            f = os.path.join(args.results3, folder, "runs", name + ".json")
            if not os.path.exists(f):
                out["bodies"][name] = {"error": "missing file", "verdict": "fail"}
                continue
            rec = json.load(open(f))
            k = int(rec.get("k", 2))
            r = safe(body_check, rec, k)
            r["arm"], r["k"] = arm, k
            out["bodies"][name] = r
            dump(path, out)
            print("BODY", name, r.get("value_lo_str", r.get("error")), r.get("exact_minus_stored"),
                  r.get("verdict"), flush=True)

    out["chains"] = {}
    cpath = os.path.join(args.results3, "newton-conefix-v2", "conefix_results.json")
    chains = [c for c in json.load(open(cpath)).get("chains", []) if "t" in c]
    for n in ARM3_N:
        rec = next((c for c in chains if c["n"] == n), None)
        out["chains"][f"n{n}"] = safe(chain_check, rec) if rec else {"error": "missing chain", "verdict": "fail"}
        dump(path, out)
        print("CHAIN", n, out["chains"][f"n{n}"].get("diff", out["chains"][f"n{n}"].get("error")), flush=True)

    b = out["bodies"]
    g = {
        "E0": "pass" if out["E0_tests"]["ok_no_skips"] else "fail",
        "E1_arm2_best": b.get("lz-free-s0", {}).get("verdict", "fail"),
        "E1_arm1_best": b.get("jinf-k2-s2", {}).get("verdict", "fail"),
        "E2_arm3_chains": "pass" if all(v.get("verdict") == "pass" for v in out["chains"].values()) else "fail",
        "E3_other_bodies": {k: v.get("verdict") for k, v in b.items() if k not in ("lz-free-s0", "jinf-k2-s2")},
    }
    g["record_certified_arm2"] = g["E0"] == "pass" and g["E1_arm2_best"] == "pass"
    g["record_certified_arm1"] = g["E0"] == "pass" and g["E1_arm1_best"] == "pass"
    g["C3_double_prime"] = "pass" if (g["E0"] == "pass" and g["E2_arm3_chains"] == "pass") else "fail"
    out["grading"] = g
    out["elapsed_s"] = round(time.time() - T0, 1)
    dump(path, out)
    print("SUMMARY " + json.dumps(g), flush=True)


if __name__ == "__main__":
    main()
