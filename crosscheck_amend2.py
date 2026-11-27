# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Amendment 2 (AMENDMENT-2.md): regrade the test gates and the independent cross-checks of
arms 3 (conefix) and 4 (straddle) on the exact bodies the first runs produced.

The first runs (Inspiron, 2026-11-27, jobs newton-conefix-v2 and newton-straddle-v1) used a
Python environment without torch, so newton_hull.py could not run, and one unit test per
arm compared values at two different apex representations. Neither affects the optimisation
or the 50-digit / interval values, whose code is unchanged. This script, run with torch
installed:

  1. runs test_conefix and test_straddle (amendment-2 versions); C0' / S0' need every test
     to pass with none skipped;
  2. reruns the pre-registered cross-checks with the same functions and tolerances
     (job_conefix.newton_hull_check / verify_poly_check, job_straddle.cross_checks /
     checks_pass) on the stored chains (C3', S3', S4');
  3. recomputes, from the stored exact inputs (t, s, d, delta), the 50-digit value and the
     rigorous enclosure of the graded bodies and compares them with the stored ones
     (a second-machine reproduction of C1 / S2 / S4);
  4. records the apex-representation diagnosis on the chain that failed the old test.

Usage: python crosscheck_amend2.py --conefix-json R/conefix_results.json \
           --straddle-json R/straddle_results.json --out-dir OUT
"""
from __future__ import annotations

import argparse
import io
import json
import math
import os
import time
import traceback
import unittest

import numpy as np

import conefix as cf
import job_conefix as jc
import job_straddle as js
import straddle as st


def run_suite(name):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames([name])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped),
            "ok_no_skips": bool(res.wasSuccessful() and len(res.skipped) == 0),
            "log": buf.getvalue()}


def torch_info():
    try:
        import torch
        return {"available": True, "version": torch.__version__}
    except Exception as exc:  # pragma: no cover
        return {"available": False, "error": repr(exc)}


def safe(fn, *a, **k):
    try:
        return fn(*a, **k)
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}


def same_number(x, y, tol="1e-40"):
    import mpmath
    mpmath.mp.dps = 50
    return bool(abs(mpmath.mpf(str(x)) - mpmath.mpf(str(y))) <= mpmath.mpf(tol))


# ---------------------------------------------------------------------------
def conefix_part(path):
    data = json.load(open(path))
    out = {"source": path, "original_grading": data.get("grading", {}), "cross_checks": {}}
    chains = [c for c in data.get("chains", []) if "t" in c]
    valid = [c for c in chains if c.get("validity", {}).get("ok")]
    best = min(valid, key=lambda c: c["dJ"]) if valid else None
    out["best_n"] = best["n"] if best else None
    for rec in chains:
        n = rec["n"]
        if n in jc.NH_CHECK_N or rec is best:
            out["cross_checks"][f"newton_hull_n{n}"] = safe(jc.newton_hull_check, rec["t"], rec["s"])
        if n in jc.VP_CHECK_N:
            out["cross_checks"][f"verify_poly_n{n}"] = safe(jc.verify_poly_check, rec["t"], rec["s"])
    cc = out["cross_checks"]
    nh = [v for k, v in cc.items() if k.startswith("newton_hull") and "error" not in v]
    vp = [v for k, v in cc.items() if k.startswith("verify_poly") and "error" not in v]
    nh_ok = bool(nh) and all(abs(v["nh_minus_closed_form"]) <= 1e-11 for v in nh)
    vp_ok = bool(vp) and all(abs(v["vp_minus_closed_form"]) <= 1e-8 + 1e-3 * abs(v["closed_form_change"]) for v in vp)
    # every pre-registered check must have run: n = 1, 4, 16, 64 and the best (newton_hull),
    # n = 1, 4, 16 (verify_poly), as far as those n exist in the run
    want_nh = {f"newton_hull_n{c['n']}" for c in chains if c["n"] in jc.NH_CHECK_N or c is best}
    want_vp = {f"verify_poly_n{c['n']}" for c in chains if c["n"] in jc.VP_CHECK_N}
    complete = all(k in cc and "error" not in cc[k] for k in want_nh | want_vp)
    out["C3_prime"] = {
        "newton_hull_max_abs_diff": max((abs(v["nh_minus_closed_form"]) for v in nh), default=None),
        "verify_poly_max_abs_diff": max((abs(v["vp_minus_closed_form"]) for v in vp), default=None),
        "n_newton_hull": len(nh), "n_verify_poly": len(vp), "all_checks_ran": complete,
        "errors": {k: v["error"] for k, v in cc.items() if "error" in v},
        "verdict": "pass" if (nh_ok and vp_ok and complete) else "fail"}
    if best is not None:
        mp_now = cf.mp_value(best["t"], best["s"])
        enc_now = safe(cf.interval_enclosure, best["t"], best["s"])
        stored = best.get("interval", {})
        out["C1_reproduction"] = {
            "n": best["n"], "dJ_mp50_stored": best.get("dJ_mp50"), "dJ_mp50_now": mp_now,
            "mp50_equal": same_number(best.get("dJ_mp50"), mp_now),
            "dJ_upper_stored": stored.get("dJ_upper"), "dJ_upper_now": enc_now.get("dJ_upper"),
            "upper_equal": (stored.get("dJ_upper") == enc_now.get("dJ_upper")),
            "upper_negative_now": enc_now.get("dJ_upper_is_negative"),
            "checks_ok_now": enc_now.get("checks", {}).get("ok"),
            "four_dJ_upper_now": enc_now.get("four_dJ_upper")}
    return out


def straddle_part(path):
    data = json.load(open(path))
    out = {"source": path, "original_grading": data.get("grading", {})}
    sr = data.get("straddle", {})
    if "d" in sr:
        cc = safe(js.cross_checks, sr["d"], sr["delta"])
        nh_ok, vp_ok = js.checks_pass(cc) if "error" not in cc else (False, False)
        out["straddle_cross_checks"] = cc
        out["S3_prime"] = {"newton_hull_ok": nh_ok, "verify_poly_ok": vp_ok,
                           "newton_hull_diff": cc.get("newton_hull", {}).get("diff"),
                           "verify_poly_diff": cc.get("verify_poly", {}).get("diff"),
                           "verdict": "pass" if (nh_ok and vp_ok) else "fail"}
        enc_now = safe(st.interval_straddle, sr["d"], sr["delta"])
        out["S2_reproduction"] = {
            "dJ_mp50_stored": sr.get("dJ_mp50"), "dJ_mp50_now": str(st.mp_value(sr["d"], sr["delta"])),
            "mp50_equal": same_number(sr.get("dJ_mp50"), st.mp_value(sr["d"], sr["delta"])),
            "dJ_upper_stored": sr.get("interval", {}).get("dJ_upper"),
            "dJ_upper_now": enc_now.get("dJ_upper"),
            "upper_equal": sr.get("interval", {}).get("dJ_upper") == enc_now.get("dJ_upper"),
            "checks_ok_now": enc_now.get("checks", {}).get("ok")}
    comb = [c for c in data.get("combined", []) if c.get("interval", {}).get("ok")]
    best = min(comb, key=lambda c: c["total"]) if comb else None
    if best is not None:
        cc = safe(js.cross_checks, best["d"], best["delta"], best["t"], best["s"], exact_change=best["total"])
        nh_ok, vp_ok = js.checks_pass(cc) if "error" not in cc else (False, False)
        up = best["interval"]["total_upper"]
        out["combined_best_n"] = best["n"]
        out["combined_cross_checks"] = cc
        out["S4_prime"] = {"n": best["n"], "total": best["total"], "total_upper": up,
                           "J_new": best["J_new"], "newton_hull_ok": nh_ok, "verify_poly_ok": vp_ok,
                           "newton_hull_diff": cc.get("newton_hull", {}).get("diff"),
                           "verify_poly_diff": cc.get("verify_poly", {}).get("diff"),
                           "verdict": "pass" if (up <= -1e-6 and nh_ok and vp_ok) else "fail"}
        ic = safe(cf.interval_enclosure, best["t"], best["s"])
        is_ = safe(st.interval_straddle, best["d"], best["delta"])
        if "error" not in ic and "error" not in is_:
            up_now = 4 * float(ic["dJ_upper"]) + 2 * float(is_["dJ_upper"]) + 1e-18
            out["S4_reproduction"] = {"total_upper_stored": up, "total_upper_now": up_now,
                                      "equal": up == up_now,
                                      "checks_ok_now": bool(ic["checks"]["ok"] and is_["checks"]["ok"]
                                                            and st.chain_end_ok(best["t"][-1], best["d"]))}
    return out


def apex_diagnosis():
    """The chain of the failed test (seed 5): interval at the binary apex vs mp_value."""
    import mpmath
    rng = np.random.default_rng(5)
    t = np.sort(rng.uniform(1.35, math.pi / 2 - 1e-3, 4))
    frac = rng.uniform(0.1, 0.9, 3)
    s = cf.abs_s(t, frac)
    mpmath.mp.dps = 50
    conv = lambda x: x if isinstance(x, mpmath.mpf) else mpmath.mpf(float(x))  # noqa: E731

    def at(a):
        mpmath.mp.dps = 50
        return cf.chain_generic(t, s, p0=(a, mpmath.mpf(0)), M=mpmath, conv=conv)["dJ"]

    a_bin, a_dec = mpmath.mpf(cf.A_LZ), mpmath.mpf(repr(cf.A_LZ))
    v_bin, v_dec = at(a_bin), at(a_dec)
    hstep = mpmath.mpf("1e-12")
    c1 = (at(a_bin + hstep) - at(a_bin - hstep)) / (2 * hstep)
    enc = cf.interval_enclosure(t, s, a_lo=cf.A_LZ, a_hi=cf.A_LZ)
    mpmath.mp.dps = 50
    return {"a_dec_minus_a_bin": mpmath.nstr(a_dec - a_bin, 10),
            "dJ_at_binary_apex": mpmath.nstr(v_bin, 25), "dJ_at_decimal_apex": mpmath.nstr(v_dec, 25),
            "gap": mpmath.nstr(v_dec - v_bin, 10), "c1": mpmath.nstr(c1, 10),
            "c1_times_da": mpmath.nstr(c1 * (a_dec - a_bin), 10),
            "point_interval_binary_apex": [enc["dJ_lower"], enc["dJ_upper"]],
            "binary_value_inside_point_interval": bool(mpmath.mpf(enc["dJ_lower"]) - mpmath.mpf("1e-30") <= v_bin
                                                       <= mpmath.mpf(enc["dJ_upper"]) + mpmath.mpf("1e-30"))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--conefix-json", required=True)
    ap.add_argument("--straddle-json", default=None)
    ap.add_argument("--out-dir", default="out-amend2")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    T0 = time.time()
    out = {"study": "newton-tall-bodies, AMENDMENT-2.md regrade of arms 3 and 4", "torch": torch_info()}
    out["tests"] = {"test_conefix": run_suite("test_conefix"), "test_straddle": run_suite("test_straddle")}
    with open(os.path.join(args.out_dir, "unittest_amend2.txt"), "w") as fh:
        for k, v in out["tests"].items():
            fh.write(f"===== {k} =====\n{v['log']}\n")
    for v in out["tests"].values():
        v.pop("log")
    out["apex_diagnosis"] = safe(apex_diagnosis)
    out["conefix"] = safe(conefix_part, args.conefix_json)
    if args.straddle_json and os.path.exists(args.straddle_json):
        out["straddle"] = safe(straddle_part, args.straddle_json)
    g = {"C0_prime": "pass" if out["tests"]["test_conefix"]["ok_no_skips"] else "fail",
         "S0_prime": "pass" if out["tests"]["test_straddle"]["ok_no_skips"] else "fail",
         "C3_prime": out["conefix"].get("C3_prime", {}).get("verdict"),
         "S3_prime": out.get("straddle", {}).get("S3_prime", {}).get("verdict"),
         "S4_prime": out.get("straddle", {}).get("S4_prime", {}).get("verdict")}
    out["grading"] = g
    out["elapsed_s"] = round(time.time() - T0, 1)
    with open(os.path.join(args.out_dir, "amend2_results.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps(g, indent=1))
    print(json.dumps(out.get("apex_diagnosis"), indent=1, default=str))


if __name__ == "__main__":
    main()
