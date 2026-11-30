#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13a3 (PREREG-ARM13A3.md): the coupling inequality P <= t w + 2A inside the sound inradius cell charge.

NOTE-ARM13A3-COUPLED.md, Lemma F: for every kappa and every lambda >= 0,

  int_cell J_t dt >= (kappa - lambda t_hi) D_sel
                     + sum_sub (tb - ta) * ( min_i [Phi_i + (p0 + lambda) P_sel(i)] - 2 lambda A_hi ),

with P_sel(i) = P_i if p0 + lambda >= 0 else P_n, and D_sel = drop_lo if kappa - lambda t_hi >= 0 else drop_hi.
lambda = 0 is exactly arm 13a's charge (arm13a2_diag.cell_bound_p, line for line).

Runs (ceiling path A = pi (1 - t), rho = 1 - t; cone A = pi (1 - t)^2, rho = 1 - t), perimeter free (sound):

  C0  ceiling N=40  main    arm13a kappas  lambda = {0}       must equal arm 13a's 1.5561637670706268
  C1  ceiling N=40  main    arm13a kappas  coupled lambdas
  C2  ceiling N=40  main    dense kappas   coupled lambdas
  C3  ceiling N=80  main    dense kappas   coupled lambdas
  C4  ceiling N=40  fine16  dense kappas   coupled lambdas
  C5  cone    N=40  main    dense kappas   coupled lambdas    (soundness: every cell <= true cost)

Usage: python arm13a3_coupled.py out.json        (pure Python; roughly 20-40 minutes)
"""
import json
import math
import sys
import time

import lemma_b as L
import arm13a_paths as A13
import arm13a2_diag as D

PI = math.pi
KAPPAS = list(A13.KAPPAS)
DENSE = list(D.DENSE)
MAIN = dict(A13.MAIN)
FINE16 = dict(D.FINE16)
LAMBDAS_ABS = [round(0.025 * i, 3) for i in range(1, 121)]
LAMBDAS_REL = [0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 3.0]


def lambda_list(p0, lam_abs, lam_rel):
    """0, the absolute values and the multiples of |p0|; every value >= 0 (each gives a valid bound)."""
    vals = set([0.0])
    for x in lam_abs:
        vals.add(float(x))
    for f in lam_rel:
        vals.add(float(f) * (-p0))
    return sorted(v for v in vals if v >= 0.0)


def cell_bound_c(t_lo, t_hi, A_lo, A_hi, drop_lo, drop_hi, rho_lo, r0, slope, anchors, kappas, Pmin, Pmax,
                 lam_abs=(), lam_rel=(), nP=32, n_sub=4, nq=160):
    """Lemma F of NOTE-ARM13A3-COUPLED.md. With lam_abs = lam_rel = () (lambda = 0 only) it is the same
    arithmetic, in the same order, as arm13a2_diag.cell_bound_p. Returns (best, best_kappa, best_lambda)."""
    slope = max(0.0, slope)
    if Pmin > Pmax:
        return L.INF, None, None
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
            cands.append(([(gam(h), m) for h, m in law.nodes(nq, "lower")], P_i, P_n))
        if not cands:
            return L.INF, None, None
        blocks.append((tb - ta, cands))
    best, best_k, best_l = -L.INF, None, None
    for kappa in kappas:
        p0 = L.psi(kappa, 0.0)
        svals = []
        for delta, cands in blocks:
            row = []
            for gs, P_i, P_n in cands:
                s = 0.0
                for g, m in gs:
                    s += (L.psi(kappa, g) - p0) * m
                row.append(s * (1.0 - L.FLOAT_MARGIN))
            svals.append(row)
        for lam in lambda_list(p0, lam_abs, lam_rel):
            kp = kappa - lam * t_hi
            c = p0 + lam
            total = kp * (drop_lo if kp >= 0.0 else drop_hi)
            mag = abs(total)
            for (delta, cands), row in zip(blocks, svals):
                Lv = L.INF
                for (gs, P_i, P_n), sm in zip(cands, row):
                    val = sm + c * (P_i if c >= 0.0 else P_n) - 2.0 * lam * A_hi
                    if val < Lv:
                        Lv = val
                total += delta * Lv
                mag += delta * abs(Lv)
            total -= L.FLOAT_MARGIN * mag
            if total > best:
                best, best_k, best_l = total, kappa, lam
    return best, best_k, best_l


def rho_path(t):
    return 1.0 - t


def path_cell(name, N, k):
    """The cell data of arm13a_paths.run_path for path name ('ceiling' or 'cone'), cell k of N."""
    Af = A13.PATHS[name]["A"]
    t0, t1 = k / float(N), (k + 1) / float(N)
    anchors = [(0.0, 1.0)]
    slope = 0.0
    if k >= 1:
        tm = (k - 1) / float(N)
        anchors += [(tm, rho_path(tm)), (t0, rho_path(t0))]
        slope = (rho_path(tm) - rho_path(t0)) * N
    A0, A1 = Af(t0), Af(t1)
    return t0, t1, A1, A0, A0 - A1, A0 - A1, rho_path(t1), rho_path(t0), slope, anchors


def run(name, N, settings, kappas, coupled):
    cells = []
    t_start = time.time()
    la = LAMBDAS_ABS if coupled else ()
    lr = LAMBDAS_REL if coupled else ()
    for k in range(N):
        args = path_cell(name, N, k)
        Pmin, Pmax = D.free_range(args[6], args[3])
        val, bk, bl = cell_bound_c(*args, kappas, Pmin, Pmax, lam_abs=la, lam_rel=lr, nP=settings["nP"],
                                   n_sub=settings["n_sub"], nq=settings["nq"])
        truth = A13.PATHS[name]["truth_cell"](args[0], args[1])
        cells.append({"k": k, "value": val, "truth": truth, "best_kappa": bk, "best_lambda": bl})
    total = sum(c["value"] for c in cells)
    return {"path": name, "N": N, "settings": settings, "kappas": "dense" if kappas is DENSE else "arm13a",
            "coupled": coupled, "total": total, "truth_total": A13.PATHS[name]["truth_total"],
            "seconds": time.time() - t_start,
            "all_finite": all(math.isfinite(c["value"]) for c in cells),
            "max_excess_over_truth": max(c["value"] - c["truth"] for c in cells),
            "kappa_at_list_edge": sum(1 for c in cells if c["best_kappa"] in (kappas[0], kappas[-1])),
            "lambda_at_list_top": sum(1 for c in cells if c["best_lambda"] is not None
                                      and c["best_lambda"] >= max(LAMBDAS_ABS) - 1e-12
                                      and c["best_lambda"] >= max(LAMBDAS_REL) * (-L.psi(c["best_kappa"], 0.0)) - 1e-12),
            "cells_with_lambda_positive": sum(1 for c in cells if c["best_lambda"]),
            "cells": cells}


PLAN = [
    ("C0", "ceiling", 40, MAIN, KAPPAS, False),
    ("C1", "ceiling", 40, MAIN, KAPPAS, True),
    ("C2", "ceiling", 40, MAIN, DENSE, True),
    ("C5", "cone", 40, MAIN, DENSE, True),
    ("C3", "ceiling", 80, MAIN, DENSE, True),
    ("C4", "ceiling", 40, FINE16, DENSE, True),
]


def main(argv):
    out_path = argv[1] if len(argv) > 1 else "arm13a3_results.json"
    res = {}
    for tag, name, N, st, ks, cp in PLAN:
        r = run(name, N, st, ks, cp)
        res[tag] = r
        print("RUN %s path=%s N=%d brackets=%s kappas=%s coupled=%s total=%.9f truth=%.9f all_finite=%s "
              "max_excess_over_truth=%.3e kappa_at_edge=%d lambda_at_top=%d cells_lambda_pos=%d seconds=%.0f"
              % (tag, name, N, "fine16" if st is FINE16 else "main", r["kappas"], cp, r["total"], r["truth_total"],
                 r["all_finite"], r["max_excess_over_truth"], r["kappa_at_list_edge"], r["lambda_at_list_top"],
                 r["cells_with_lambda_positive"], r["seconds"]))
        sys.stdout.flush()
    tot = {t: res[t]["total"] for t in res}
    gates = {
        "J1_C0_reproduces_arm13a": abs(tot["C0"] - 1.5561637670706268) <= 1e-9,
        "J2_all_runs_finite_and_below_truth": all(res[t]["all_finite"] and res[t]["max_excess_over_truth"] <= 1e-9
                                                  for t in res),
        "J3_supersets_not_lower": tot["C1"] >= tot["C0"] - 1e-12 and tot["C2"] >= tot["C1"] - 1e-12,
    }
    parts = {"coupling_gain_C1_minus_C0": tot["C1"] - tot["C0"],
             "dense_gain_C2_minus_C1": tot["C2"] - tot["C1"],
             "grid_gain_C3_minus_C2": tot["C3"] - tot["C2"],
             "bracket_gain_C4_minus_C2": tot["C4"] - tot["C2"],
             "cone_C5_over_pi": tot["C5"] / PI}
    preds = {
        "P13a3_1_coupling_gain_at_least_0_01": parts["coupling_gain_C1_minus_C0"] >= 0.01,
        "P13a3_2_C2_above_pi_over_2": tot["C2"] > PI / 2.0,
        "P13a3_3_C3_above_1_60": tot["C3"] > 1.60,
        "P13a3_4_C5_cone_at_least_0_97_pi": tot["C5"] >= 0.97 * PI,
    }
    summary = {"totals": tot, "parts": parts, "gates": gates, "predictions": preds, "pi_over_2": PI / 2.0,
               "lambdas_abs": LAMBDAS_ABS, "lambdas_rel": LAMBDAS_REL, "dense_kappas": DENSE, "main": MAIN,
               "fine16": FINE16}
    with open(out_path, "w") as fh:
        json.dump({"summary": summary, "runs": res}, fh, indent=1)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
