#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13a2 (PREREG-ARM13A2.md): where does the per-cell inradius charge lose on the ceiling path?

Arm 13a (GRADE-ARM13A.md) charged the ceiling path A = pi (1 - t), rho = 1 - t with the sound cell bound of
lemma_b.py and got 1.5562 at N = 40 (main settings), 1.5816 at N = 40 (fine) and 1.5893 at N = 80, against a
per-level value of 1.6727 with the true perimeter. This script splits the gap into its parts by changing one
ingredient at a time:

  kappa list   24 values (arm 13a)  ->  those plus 0.05, 0.10, ..., 3.00 ("dense")
  perimeter    free in [2 pi rho_lo, min(Q(A_hi), 2 A_hi / rho_lo)] (sound)  ->  the ceiling body's own
               range [pi (2 - t1), pi (2 - t0)] ("known"; a diagnostic only, a programme cannot know P)
  brackets     nP 32, n_sub 4, nq 160 ("main")  ->  nP 64, n_sub 16, nq 320 ("fine16")
  grid         N = 40, 80, 160

Runs with the perimeter free are sound charges of this one path (same argument as arm 13a). Runs with the
perimeter known are not bounds for any programme and are labelled so.

Usage: python arm13a2_diag.py out.json        (pure Python; roughly 30-90 minutes)
"""
import json
import math
import sys
import time

import lemma_b as L
import arm13a_paths as A13

PI = math.pi
KAPPAS = list(A13.KAPPAS)
DENSE = sorted(set(KAPPAS + [round(0.05 * i, 2) for i in range(1, 61)]))
MAIN = dict(A13.MAIN)
FINE16 = {"nP": 64, "n_sub": 16, "nq": 320}


def cell_bound_p(t_lo, t_hi, A_lo, A_hi, drop_lo, drop_hi, rho_lo, r0, slope, anchors, kappas, Pmin, Pmax,
                 nP=32, n_sub=4, nq=160):
    """lemma_b.cell_bound with the perimeter range [Pmin, Pmax] given by the caller. With
    Pmin = 2 pi rho_lo and Pmax = min(Q(A_hi), 2 A_hi / rho_lo) (times 1 + 1e-12) it is the same computation,
    line for line, as lemma_b.cell_bound (checked by test_arm13a2.py)."""
    slope = max(0.0, slope)
    if Pmin > Pmax:
        return L.INF, None
    blocks = []
    for j in range(n_sub):
        ta = t_lo + (t_hi - t_lo) * j / n_sub
        tb = t_lo + (t_hi - t_lo) * (j + 1) / n_sub
        rho_up = max(r0 - slope * (ta - t_lo), rho_lo, L.RHO_FLOOR)
        gam = L.gamma_fn(tb, anchors)
        cands = []
        for i in range(nP):
            P_i = Pmin + (Pmax - Pmin) * i / nP
            P_n = Pmin + (Pmax - Pmin) * (i + 1) / nP
            if L.max_mean(rho_up, P_n) * (1.0 + 1e-9) < 2.0 * A_lo:
                continue
            rp = rho_up if P_i <= 0.0 else min(rho_up, 2.0 * A_hi / P_i)
            law = L.Law(A_hi, P_i, rp)
            cands.append(([(gam(h), m) for h, m in law.nodes(nq, "lower")], P_n))
        if not cands:
            return L.INF, None
        blocks.append((tb - ta, cands))
    best, best_k = -L.INF, None
    for kappa in kappas:
        p0 = L.psi(kappa, 0.0)
        total = kappa * (drop_lo if kappa >= 0.0 else drop_hi)
        mag = abs(total)
        for delta, cands in blocks:
            Lv = L.INF
            for gs, P_n in cands:
                s = 0.0
                for g, m in gs:
                    s += (L.psi(kappa, g) - p0) * m
                val = s * (1.0 - L.FLOAT_MARGIN) + p0 * P_n
                if val < Lv:
                    Lv = val
            total += delta * Lv
            mag += delta * abs(Lv)
        total -= L.FLOAT_MARGIN * mag
        if total > best:
            best, best_k = total, kappa
    return best, best_k


def free_range(rho_lo, A_hi):
    Pmin = 2.0 * PI * rho_lo
    Pmax = L.elementary_U(A_hi) * (1.0 + 1e-12)
    if rho_lo > 0.0:
        Pmax = min(Pmax, 2.0 * A_hi / rho_lo * (1.0 + 1e-12))
    return Pmin, Pmax


def run(N, settings, kappas, perimeter):
    """Charge the ceiling path on N cells. perimeter is 'free' (sound) or 'known' (diagnostic)."""
    cells = []
    t_start = time.time()
    for k in range(N):
        t0, t1 = k / float(N), (k + 1) / float(N)
        anchors = [(0.0, 1.0)]
        slope = 0.0
        if k >= 1:
            tm = (k - 1) / float(N)
            anchors += [(tm, 1.0 - tm), (t0, 1.0 - t0)]
            slope = ((1.0 - tm) - (1.0 - t0)) * N
        A0, A1 = PI * (1.0 - t0), PI * (1.0 - t1)
        rho_lo, r0 = 1.0 - t1, 1.0 - t0
        if perimeter == "free":
            Pmin, Pmax = free_range(rho_lo, A0)
        else:
            Pmin, Pmax = PI * (2.0 - t1), PI * (2.0 - t0)
        val, bk = cell_bound_p(t0, t1, A1, A0, A0 - A1, A0 - A1, rho_lo, r0, slope, anchors, kappas, Pmin, Pmax,
                               nP=settings["nP"], n_sub=settings["n_sub"], nq=settings["nq"])
        truth = A13.PATHS["ceiling"]["truth_cell"](t0, t1)
        cells.append({"k": k, "value": val, "truth": truth, "best_kappa": bk})
    total = sum(c["value"] for c in cells)
    return {"N": N, "settings": settings, "kappas": "dense" if kappas is DENSE else "arm13a",
            "perimeter": perimeter, "total": total, "seconds": time.time() - t_start,
            "all_finite": all(math.isfinite(c["value"]) for c in cells),
            "max_excess_over_truth": max(c["value"] - c["truth"] for c in cells),
            "kappa_at_list_edge": sum(1 for c in cells if c["best_kappa"] in (kappas[0], kappas[-1])),
            "cells": cells}


def lower_riemann_relaxed(N):
    """sum over cells of (1/N) x the per-level bound at the cell's lower end (the per-level bound with the true
    P increases in t on this path, GRADE-INRADIUS.md); a reference, not a bound used anywhere."""
    return sum(A13.ceiling_relaxed(k / float(N)) for k in range(N)) / N


PLAN = [
    ("R0", 40, MAIN, KAPPAS, "free"),
    ("R1", 40, MAIN, DENSE, "free"),
    ("R2", 40, MAIN, KAPPAS, "known"),
    ("R3", 40, FINE16, KAPPAS, "free"),
    ("R4", 40, FINE16, DENSE, "known"),
    ("R6", 160, MAIN, KAPPAS, "free"),
    ("R5", 80, FINE16, DENSE, "free"),
]


def main(argv):
    out_path = argv[1] if len(argv) > 1 else "arm13a2_results.json"
    res = {}
    for tag, N, st, ks, per in PLAN:
        r = run(N, st, ks, per)
        res[tag] = r
        print("RUN %s N=%d brackets=%s kappas=%s perimeter=%s total=%.9f all_finite=%s max_excess_over_truth=%.3e "
              "kappa_at_edge=%d seconds=%.0f" % (tag, N, "fine16" if st is FINE16 else "main", r["kappas"], per,
                                                 r["total"], r["all_finite"], r["max_excess_over_truth"],
                                                 r["kappa_at_list_edge"], r["seconds"]))
        sys.stdout.flush()
    lr = {N: lower_riemann_relaxed(N) for N in (40, 80, 160)}
    for N in (40, 80, 160):
        print("REF lower_riemann_relaxed N=%d %.9f" % (N, lr[N]))
    tot = {t: res[t]["total"] for t in res}
    sound = ["R0", "R1", "R3", "R5", "R6"]
    gates = {
        "H1_reproduces_arm13a": abs(tot["R0"] - 1.5561637670706268) <= 1e-9,
        "H2_sound_runs_below_truth": all(res[t]["all_finite"] and res[t]["max_excess_over_truth"] <= 1e-9
                                         for t in sound),
        "H3_supersets_not_lower": tot["R1"] >= tot["R0"] - 1e-12 and tot["R3"] >= tot["R0"] - 1e-9,
    }
    parts = {"kappa_gain_R1_minus_R0": tot["R1"] - tot["R0"],
             "known_P_gain_R2_minus_R0": tot["R2"] - tot["R0"],
             "bracket_gain_R3_minus_R0": tot["R3"] - tot["R0"],
             "all_three_R4_minus_R0": tot["R4"] - tot["R0"],
             "gap_R4_to_lower_riemann_40": lr[40] - tot["R4"]}
    preds = {
        "P13a2_1_kappa_gain_at_least_0_005": parts["kappa_gain_R1_minus_R0"] >= 0.005,
        "P13a2_2_known_P_gain_at_least_0_02": parts["known_P_gain_R2_minus_R0"] >= 0.02,
        "P13a2_3_R5_above_1_60": tot["R5"] > 1.60,
        "P13a2_4_R6_above_pi_over_2": tot["R6"] > PI / 2.0,
    }
    summary = {"totals": tot, "lower_riemann_relaxed": lr, "parts": parts, "gates": gates,
               "predictions": preds, "dense_kappas": DENSE, "fine16": FINE16, "main": MAIN}
    with open(out_path, "w") as fh:
        json.dump({"summary": summary, "runs": res}, fh, indent=1)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
