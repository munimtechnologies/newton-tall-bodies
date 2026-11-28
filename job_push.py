# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 7 of newton-tall-bodies (pre-registered in AMENDMENT-6.md): push the infinite-height
record further.

Arm 2's gain over the Lokutsievskiy-Zelikin value was still growing at its last refinement level
(+1.4e-5) when its 190-minute budget ran out. This arm restarts from arm 2's two final bodies
(results3/newton-lz-v1/runs/lz-free-s{0,1}.json, field best_params) with six more refinement
levels at finer offsets and a 330-minute budget each, with the same optimiser (job_lz.LZProblem,
D_2 symmetry, profile points kept on the axis). The final body of each run is then evaluated by
three evaluators: newton_hull (fine quadrature), verify_poly (independent sampled-rim polytope,
extrapolated) and exact_hull (exact rim, 60 and 90 digits; fixed under AMENDMENT-6.md).

Usage: python job_push.py --results3 R3 --out-dir OUT [--minutes-scale 1.0] [--skip-tests]
Writes OUT/runs/<name>.json after every level, OUT/unittest_push.txt and OUT/push_results.json.
"""
from __future__ import annotations

import argparse
import io
import json
import math
import multiprocessing as mp
import os
import time
import traceback
import unittest

BEST_SO_FAR = 2.139803452352976    # arm 2, lz-free-s0, exact-rim value (results6/exact_results.json)
LZ = 2.140225047120                # Lokutsievskiy-Zelikin, best published (LWZ 2022, Sec. 6.3)
RECORD_MARGIN = 1e-6               # a new record must beat BEST_SO_FAR by at least this
AGREE_TOL = 1e-7                   # |verify_poly - exact_hull|
PREC_TOL = 1e-45                   # |60-digit - 90-digit|
SUPPORT_TOL = 1e-12
PRED_LO, PRED_HI = 2.13976, 2.13979   # pre-registered point prediction (exploratory, no bearing on Q1)

SPECS = [  # name, arm-2 start run, rng seed, minutes
    ("push-s0", "lz-free-s0", 0, 330),
    ("push-s1", "lz-free-s1", 1, 330),
]
LEVELS7 = [  # (eps for new points, max new points, maxiter); a final polish level follows
    (3e-5, 300, 3000),
    (1e-5, 300, 3000),
    (1e-5, 400, 4000),
    (3e-6, 400, 4000),
    (3e-6, 500, 5000),
    (1e-6, 500, 5000),
]
POLISH = (None, 0, 6000)


def _dump(path, rec):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1, default=str)
    os.replace(tmp, path)


def exact_check(best_params, k=2):
    import exact_hull as eh
    t0 = time.time()
    pts = eh.dihedral_images(best_params, k)
    r = eh.evaluate_twice(pts)
    r["seconds"] = round(time.time() - t0, 1)
    return r


def run_push(spec, results3, out_dir, scale):
    import numpy as np
    import torch
    import job_lz as jl
    torch.set_num_threads(1)
    name, src, seed, minutes = spec
    rng = np.random.default_rng(seed)
    path = os.path.join(out_dir, "runs", f"{name}.json")
    rec = {"name": name, "start_run": src, "seed": seed, "budget_minutes": minutes * scale, "history": []}
    prob = jl.LZProblem(k=2, delta=0.0, H=1.0)
    t0 = time.time()
    budget = minutes * 60.0 * scale
    best = (math.inf, None)
    try:
        start = json.load(open(os.path.join(results3, "newton-lz-v1", "runs", src + ".json")))
        params = np.asarray(start["best_params"], dtype=float)
        rec["start_stored_value"] = float(start["best_value"])
        rec["start_value"] = prob.value(params)
        best = (rec["start_value"], params.copy())
        plan = LEVELS7 + [POLISH]
        for lvl, (eps, max_new, maxiter) in enumerate(plan):
            left = budget - (time.time() - t0)
            if left < 30:
                break
            if eps is not None:
                try:
                    params = prob.refine(params, eps=eps, max_new=max_new, rng=rng)
                except Exception as exc:          # keep the current body; record why
                    rec.setdefault("refine_errors", []).append(f"level {lvl}: {type(exc).__name__}: {exc}")
            left = budget - (time.time() - t0)
            share = left / max(1, len(plan) - lvl)
            params, _ = prob.optimise(params, maxiter=maxiter, time_limit=share)
            params = prob.active(params)
            v = prob.value(params)
            if v < best[0]:
                best = (v, params.copy())
            rec["history"].append({"level": lvl, "eps": eps, "value": v, "minus_lz": v - LZ,
                                   "minus_best_so_far": v - BEST_SO_FAR, "n_params": int(len(params)),
                                   "n_off_axis": int(np.sum(params[:, 1] != 0.0)),
                                   "elapsed_s": round(time.time() - t0, 1), "evals": prob.n_eval,
                                   "failed_evals": prob.n_fail})
            rec["best_value"] = best[0]
            rec["best_params"] = best[1].tolist()
            _dump(path, rec)
        rec["best_value"] = best[0]
        rec["best_params"] = best[1].tolist()
        rec["opt_elapsed_s"] = round(time.time() - t0, 1)
        _dump(path, rec)
        try:
            rec["verification"] = jl.verify(prob, best[1], 0.0)
        except Exception as exc:
            rec["verification"] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
        _dump(path, rec)
        try:
            rec["exact"] = exact_check(rec["best_params"], 2)
        except Exception as exc:
            rec["exact"] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
        rec["status"] = "ok"
    except Exception as exc:
        rec["status"] = "error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
    rec["elapsed_s"] = round(time.time() - t0, 1)
    _dump(path, rec)
    return rec


def judge_run(rec):
    """Pre-registered record checks (AMENDMENT-6.md, Q1) for one run. Pure function."""
    ex = rec.get("exact") or {}
    ver = rec.get("verification") or {}
    if rec.get("status") != "ok" or "value_float" not in ex or "independent_check" not in ver:
        return {"verdict": "fail", "reason": "missing evaluation",
                "exact_error": ex.get("error"), "verification_error": ver.get("error")}
    val = float(ex["value_float"])
    vp_val = float(ver["independent_check"]["value"])
    checks = {
        "below_best_so_far_by_1e-6": val <= BEST_SO_FAR - RECORD_MARGIN,
        "verify_poly_agrees_1e-7": abs(vp_val - val) <= AGREE_TOL,
        "precision_60_vs_90": float(ex["precision_diff_float"]) < PREC_TOL and bool(ex["same_structure"]),
        "support": float(ex["max_support_violation"]) <= SUPPORT_TOL,
        "admissible": float(ex["max_height"]) <= 1.0 and float(ex["max_radius"]) < 1.0,
    }
    out = {"exact_value": val, "exact_value_str": ex.get("value_str"), "verify_poly_value": vp_val,
           "verify_poly_minus_exact": vp_val - val,
           "newton_hull_fine_minus_exact": (float(ver["value_fine_quadrature"]) - val)
           if "value_fine_quadrature" in ver else None,
           "gain_over_best_so_far": BEST_SO_FAR - val, "gain_over_lz": LZ - val,
           "checks": checks}
    out["verdict"] = "pass" if all(checks.values()) else "fail"
    return out


def grade(tests, recs):
    """Q0 (tests), Q1 (record), P7 (prediction, exploratory). Pure function."""
    g = {"Q0_tests": "pass" if (tests and tests.get("ok_no_skips")) else "fail"}
    runs = {r.get("name", f"run{i}"): judge_run(r) for i, r in enumerate(recs)}
    g["runs"] = runs
    passing = [(v["exact_value"], k) for k, v in runs.items() if v["verdict"] == "pass"]
    g["Q1_record"] = "pass" if (g["Q0_tests"] == "pass" and passing) else "fail"
    g["record_run"] = min(passing)[1] if passing else None
    evaluated = [v["exact_value"] for v in runs.values() if "exact_value" in v]
    best = min(evaluated) if evaluated else None
    g["best_exact_value"] = best
    g["P7_prediction_2.13976_to_2.13979"] = (None if best is None else
                                            ("correct" if PRED_LO <= best <= PRED_HI else "wrong"))
    return g


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_exact_hull", "test_push"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest_push.txt"), "w") as fh:
        fh.write(buf.getvalue())
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok_no_skips": bool(res.wasSuccessful() and not res.skipped)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results3", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--minutes-scale", type=float, default=1.0)
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, "push_results.json")
    T0 = time.time()
    out = {"study": "newton-tall-bodies arm 7, pre-registered in AMENDMENT-6.md",
           "constants": {"best_so_far": BEST_SO_FAR, "lz": LZ, "record_margin": RECORD_MARGIN,
                         "agree_tol": AGREE_TOL, "precision_tol": PREC_TOL, "support_tol": SUPPORT_TOL,
                         "prediction": [PRED_LO, PRED_HI]},
           "levels": LEVELS7 + [list(POLISH)], "specs": SPECS}
    out["tests"] = None if args.skip_tests else run_tests(args.out_dir)
    _dump(path, out)
    print("Q0", out["tests"], flush=True)
    ctx = mp.get_context("spawn")
    with ctx.Pool(len(SPECS)) as pool:
        recs = pool.starmap(run_push, [(s, args.results3, args.out_dir, args.minutes_scale) for s in SPECS])
    out["runs"] = [{"name": r.get("name"), "status": r.get("status"), "error": r.get("error"),
                    "start_value": r.get("start_value"), "best_value": r.get("best_value"),
                    "n_params": len(r.get("best_params") or []),
                    "history": [(h["level"], h["value"]) for h in r.get("history", [])]} for r in recs]
    out["grading"] = grade(out["tests"], recs)
    out["elapsed_s"] = round(time.time() - T0, 1)
    _dump(path, out)
    for name, v in out["grading"]["runs"].items():
        print("RUN", name, v.get("exact_value_str") or v.get("reason"), v.get("verify_poly_minus_exact"),
              v["verdict"], flush=True)
    print("SUMMARY " + json.dumps({k: v for k, v in out["grading"].items() if k != "runs"}), flush=True)


if __name__ == "__main__":
    main()
