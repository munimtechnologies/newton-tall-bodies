#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13a (PREREG-ARM13A.md): charge the sound inradius cell bound of lemma_b.py along two index paths.

  ceiling: A = pi (1 - t), rho = 1 - t. This is the path of the hull of the disk and a centred segment of
           half-length pi/4 (true drag 7 pi^3 / 96 = 2.26087), the path that sets the pi/2 ceiling of the old
           coupled programme (NOTE-ARM10-CEILING.md, NOTE-ARM11-RIGIDITY.md). Per-level bound with the true
           P: 1.672710 (GRADE-INRADIUS.md).
  cone:    A = pi (1 - t)^2, rho = 1 - t (true drag pi).

Each cell [t_k, t_k+1] is charged exactly as a three-dimensional programme with state (A_k, rho_k-1, rho_k)
would charge it on that index path: A in [A(t_k+1), A(t_k)], the exact drop, rho in [rho(t_k+1),
rho(t_k) - slope (t - t_k)] with the chord slope of the previous cell, anchors at 0, t_k-1 and t_k, and P free
in its whole range. The question is whether the ceiling path costs more than pi/2 under this charge.

Usage: python arm13a_paths.py out.json        (pure Python, a few minutes)
"""
import json
import math
import sys
import time

import lemma_b as L

PI = math.pi
C_SEG = PI / 4.0
KAPPAS = [-30.0, -10.0, -3.0, -1.0, -0.3, 0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0,
          4.5, 6.0, 9.0, 13.0, 20.0, 30.0, 50.0]
MAIN = {"nP": 32, "n_sub": 4, "nq": 160}
FINE = {"nP": 64, "n_sub": 8, "nq": 320}


def hull_I(c=C_SEG):
    return 4.0 * (PI / 2.0 - 3.0 * c + 3.0 * PI * c * c / 4.0 - 2.0 * c ** 3 / 3.0)


def rho_path(t):
    return 1.0 - t


PATHS = {
    "ceiling": {
        "A": lambda t: PI * (1.0 - t),
        "truth_cell": lambda t0, t1: hull_I() * ((1 - t0) ** 2 - (1 - t1) ** 2) / 2.0 + 2.0 * C_SEG * (t1 ** 2 - t0 ** 2),
        "truth_total": 7.0 * PI ** 3 / 96.0,
    },
    "cone": {
        "A": lambda t: PI * (1.0 - t) ** 2,
        "truth_cell": lambda t0, t1: PI * ((1 - t0) ** 2 - (1 - t1) ** 2),
        "truth_total": PI,
    },
}


def ceiling_relaxed(t):
    """Per-level bound on the ceiling path with the true P (as in check_inradius_note.py)."""
    if t >= 1.0:
        return PI
    law = L.Law(PI * (1.0 - t), PI * (2.0 - t), 1.0 - t)
    return L.level_primal(law, L.gamma_fn(t, [(0.0, 1.0)]), PI)[0]


def run_path(name, N, settings):
    spec = PATHS[name]
    Af = spec["A"]
    cells = []
    t_start = time.time()
    for k in range(N):
        t0, t1 = k / float(N), (k + 1) / float(N)
        anchors = [(0.0, 1.0)]
        slope = 0.0
        if k >= 1:
            tm = (k - 1) / float(N)
            anchors += [(tm, rho_path(tm)), (t0, rho_path(t0))]
            slope = (rho_path(tm) - rho_path(t0)) * N
        A0, A1 = Af(t0), Af(t1)
        val, info = L.cell_bound(t0, t1, A1, A0, A0 - A1, A0 - A1, rho_path(t1), rho_path(t0), slope, anchors,
                                 KAPPAS, nP=settings["nP"], n_sub=settings["n_sub"], nq=settings["nq"],
                                 detail=True)
        cell = {"k": k, "t0": t0, "t1": t1, "value": val, "truth": spec["truth_cell"](t0, t1),
                "best_kappa": info["best_kappa"], "skipped_intervals": info["skipped_intervals"],
                "regimes": info["regimes"]}
        if name == "ceiling":
            cell["relaxed_t1_x_dt"] = ceiling_relaxed(t1) / N
        cells.append(cell)
    total = sum(c["value"] for c in cells)
    res = {"path": name, "N": N, "settings": settings, "total": total, "truth_total": spec["truth_total"],
           "seconds": time.time() - t_start, "cells": cells,
           "all_finite": all(math.isfinite(c["value"]) for c in cells),
           "max_excess_over_truth": max(c["value"] - c["truth"] for c in cells)}
    if name == "ceiling":
        res["max_excess_over_relaxed"] = max(c["value"] - c["relaxed_t1_x_dt"] for c in cells)
        res["kappa_at_list_edge"] = sum(1 for c in cells if c["best_kappa"] in (KAPPAS[0], KAPPAS[-1]))
    return res


def main(argv):
    out_path = argv[1] if len(argv) > 1 else "arm13a_results.json"
    runs = []
    plan = [("cone", 10, MAIN), ("cone", 20, MAIN), ("cone", 40, MAIN),
            ("ceiling", 10, MAIN), ("ceiling", 20, MAIN), ("ceiling", 40, MAIN), ("ceiling", 80, MAIN),
            ("ceiling", 40, FINE)]
    for name, N, st in plan:
        r = run_path(name, N, st)
        runs.append(r)
        tag = "fine" if st is FINE else "main"
        extra = ""
        if name == "ceiling":
            extra = " max_excess_over_relaxed=%.3e kappa_at_edge=%d" % (r["max_excess_over_relaxed"],
                                                                       r["kappa_at_list_edge"])
        print("PATH %s N=%d %s total=%.9f truth=%.9f all_finite=%s max_excess_over_truth=%.3e%s seconds=%.0f"
              % (name, N, tag, r["total"], r["truth_total"], r["all_finite"], r["max_excess_over_truth"], extra,
                 r["seconds"]))
        sys.stdout.flush()
    relaxed_mid = sum(ceiling_relaxed((k + 0.5) / 400.0) for k in range(400)) / 400.0

    def get(name, N, st):
        for r in runs:
            if r["path"] == name and r["N"] == N and r["settings"] is st:
                return r
    ce = {N: get("ceiling", N, MAIN)["total"] for N in (10, 20, 40, 80)}
    ce_fine = get("ceiling", 40, FINE)["total"]
    co40 = get("cone", 40, MAIN)["total"]
    gates = {
        "G1_cone_sound": all(r["max_excess_over_truth"] <= 1e-9 and r["all_finite"] for r in runs if r["path"] == "cone"),
        "G2_ceiling_sound": all(r["max_excess_over_truth"] <= 1e-9 and r["max_excess_over_relaxed"] <= 1e-6
                                and r["all_finite"] for r in runs if r["path"] == "ceiling"),
        "G3_refinement_not_lower": ce_fine >= ce[40] - 1e-9,
    }
    preds = {
        "P13a_1_ceiling40_above_pi_over_2": ce[40] > PI / 2.0,
        "P13a_2_ceiling40_at_least_1_60": ce[40] >= 1.60,
        "P13a_3_ceiling_increases_10_20_40": ce[10] < ce[20] < ce[40],
        "P13a_4_cone40_at_least_0_95_pi": co40 >= 0.95 * PI,
    }
    summary = {"ceiling_main": ce, "ceiling_fine_40": ce_fine, "cone_main_40": co40,
               "ceiling_relaxed_midpoint_400": relaxed_mid, "pi_over_2": PI / 2.0, "gates": gates,
               "predictions": preds, "kappas": KAPPAS, "main": MAIN, "fine": FINE}
    with open(out_path, "w") as fh:
        json.dump({"summary": summary, "runs": runs}, fh, indent=1)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
