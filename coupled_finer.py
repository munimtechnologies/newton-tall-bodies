#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10d of newton-tall-bodies (PREREG-COUPLED-FINER.md): the coupled floor on grids up to N = 800, M = 256,000.

The theorem (COUPLED-BOUND.md, Theorem 2 and Lemma 6) and the programme do not change: every run is
coupled_fine.run_one, i.e. coupled_fine.dp_fast (the same minimum as coupled_bound.dp, checked in all eight
settings by test_coupled_fine.py) followed by the path recomputation and the checks of arm 10b. This file only
names the new grids, the reproduction gate H1, and the exploratory error model of PREREG-COUPLED-FINER.md,
section 3, whose predictions are graded but never used for a claim.

Usage: python coupled_finer.py OUT_DIR E|F|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/coupled_finer_results.json after every run.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import coupled_bound as cb
import coupled_fine as cf

INT16_MAX = 32767
REF_100_8000 = 1.4038054819003556     # arm 10b plan B (results10b/plan-B), equal to the published 1.403805482

PLANS = {
    # (perimeter bound, time steps N, area cells M), in this order
    "E": [("bogosel", 100, 8000), ("bogosel", 400, 128000), ("bogosel", 800, 256000)],
    "F": [("bogosel", 100, 8000), ("bogosel", 800, 128000), ("elem", 800, 256000)],
    "quick": [("bogosel", 20, 1000), ("elem", 40, 4000)],
}

# Exploratory model value(N, M) ~ V* - alpha N/M - beta/N (PREREG-COUPLED-FINER.md, section 3).
# Bogosel: fitted exactly on arm 10b plan B's (100, 8000), (100, 64000), (400, 64000).
# Elementary: fitted exactly on (100, 8000) and (200, 16000) of arm 10 and (200, 64000) of arm 10b.
MODEL = {"bogosel": (1.466653823, 2.714816, 2.891314),
         "elem": (1.450191155, 2.615039, 3.071815)}


def model_value(kind: str, N: int, M: int) -> float:
    v_star, alpha, beta = MODEL[kind]
    return v_star - alpha * N / M - beta / N


def summarise(res, plan):
    runs = res["runs"]
    val = {(r["U"], r["N"], r["M"]): r["bound_lo"] for r in runs}
    reasons = []
    for r in runs:
        bad = [k for k, v in r["checks"].items() if not v]
        if r["max_band"] > INT16_MAX:
            bad.append("band_over_int16")
        if bad:
            reasons.append("%s %d %d: %s" % (r["U"], r["N"], r["M"], ",".join(bad)))
    repro = None
    if ("bogosel", 100, 8000) in val:
        repro = abs(val[("bogosel", 100, 8000)] - REF_100_8000) <= 1e-10
        if not repro:
            reasons.append("H1: reproduction of (100, 8000) failed")
    elif plan in ("E", "F"):
        reasons.append("H1: reproduction run missing")
    new = {k: v for k, v in val.items() if k != ("bogosel", 100, 8000)}
    errors = {"%s_%d_%d" % k: v - model_value(*k) for k, v in new.items()}

    def get(k):
        return val.get(k)

    b800 = get(("bogosel", 800, 256000))
    b400 = get(("bogosel", 400, 128000))
    e800 = get(("elem", 800, 256000))
    bog = [v for (k, _, _), v in new.items() if k == "bogosel"]
    elem = [v for (k, _, _), v in new.items() if k == "elem"]
    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "reproduction_ok": repro,
        "bogosel_best_new": max(bog) if bog else None,
        "elem_best_new": max(elem) if elem else None,
        "values": {"%s_%d_%d" % k: v for k, v in val.items()},
        "model_errors": errors,
        "PG1_bogosel_800x256000_in_1.450_1.459": None if b800 is None else 1.450 <= b800 <= 1.459,
        "PG3_bogosel_400x128000_within_0.003_of_model": (None if b400 is None
                                                          else abs(b400 - model_value("bogosel", 400, 128000))
                                                          <= 0.003),
        "PG4_elem_800x256000_in_1.434_1.442": None if e800 is None else 1.434 <= e800 <= 1.442,
        "PG5_this_plan_all_within_0.002_of_model": (None if not errors
                                                     else all(abs(e) <= 0.002 for e in errors.values())),
        "note": "PG2 compares plans E and F and is graded by hand.",
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: coupled_finer.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 10d, pre-registered in PREREG-COUPLED-FINER.md",
           "theorem": "COUPLED-BOUND.md Theorem 2 and Lemma 6 (unchanged)",
           "constants": {"CAP_FINE": cf.CAP_FINE, "SAFETY": cf.SAFETY, "SLACK": cf.SLACK, "UP": cb.UP,
                         "record_hi": cb.RECORD_HI, "model": MODEL}, "plan": plan, "runs": []}
    ucache = {}
    for kind, N, M in PLANS[plan]:
        r = cf.run_one(kind, N, M, ucache)
        r["model_value"] = model_value(kind, N, M)
        res["runs"].append(r)
        print("RUN", kind, N, M, "bound_lo=%.9f" % r["bound_lo"], "dp=%.15f" % r["dp_value"],
              "ok=%s" % r["ok"], "band=%d" % r["max_band"], "Nh=%.5f" % r["area_rounding_Nh"],
              "model=%.6f" % r["model_value"], "s=%.1f" % r["seconds"], flush=True)
        print("CHECK", kind, N, M, json.dumps(r["checks"]), "rel=%.2e" % r["path_rel_diff"],
              "cone=%.9f radial=%.9f ceiling=%.9f" % (r["known_paths"]["cone"]["cost"],
                                                      r["known_paths"]["radial"]["cost"],
                                                      r["known_paths"]["ceiling"]["cost"]), flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "coupled_finer_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
