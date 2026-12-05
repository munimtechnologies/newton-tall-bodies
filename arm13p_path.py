#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13p (PREREG-ARM13P.md): does the inradius cell charge lift the two-dimensional optimum's own path?

The coupled two-dimensional programme (COUPLED-BOUND.md, arm 10c) gives its floor on one cheapest area path
A*(t). If a three-dimensional programme with state (A, rho) is ever to beat that floor, it must charge A* (with
every inradius profile rho the adversary may pair with it) clearly more than the two-dimensional charge does.
This script charges A* with arm 13a3's sound coupled inradius cell bound (arm13a3_coupled.cell_bound_c, the
exact function graded in GRADE-ARM13A3.md) for a family of inradius profiles, cell by cell, next to the
two-dimensional cell charge of the same cell, and reports the gain of the per-cell maximum over the
two-dimensional charge.

Paths (all read or defined here; none is fitted to the answer):
  ceiling  A = pi (1 - t), rho = 1 - t: control; N = 40 and 80 must reproduce arm 13a3's C2 and C3 exactly.
  cone     A = pi (1 - t)^2, rho = 1 - t: soundness control against the cone's true cell drag.
  Aelem    the cheapest path of the (400, 32000) elementary run of arm 10c plan D (value 1.44085), stored at
           t = 0, 0.01, ..., 1 in results10c/plan-D/split_out/coupled_split_results.json; linear in between.
  Abog     the same for the (800, 32000) Bogosel run (value 1.45958).
Inradius profiles on a path (each nonincreasing, each <= sqrt(A / pi), rho(0) = 1):
  c0   min(1 - t, sqrt(A/pi))            (the least inradius any body can have: rho >= 1 - t by concavity)
  c05  min(1 - t + t (1 - t) / 2, sqrt(A/pi))
  c1   min(1 - t^2, sqrt(A/pi))
  max  sqrt(A/pi)                         (the largest: a centred disk of the slice's full area)

Nothing here is a floor. Each total is the charge a three-dimensional programme would put on one state path; the
minimum of such a programme is at most the smallest of them.

Usage: python arm13p_path.py OUT_DIR [quick]
"""
import bisect
import json
import math
import os
import sys
import time

import lemma_b as L
import arm13a_paths as A13
import arm13a2_diag as D
import arm13a3_coupled as C

PI = math.pi
DENSE = C.DENSE
MAIN = dict(C.MAIN)
RESULTS_10C = os.path.join("results10c", "plan-D", "split_out", "coupled_split_results.json")
KEY_ELEM = "elem_400_32000"
KEY_BOG = "bogosel_800_32000"
C2_REF = 1.5799049562118657           # GRADE-ARM13A3.md, run C2 (ceiling, N = 40, main, dense, coupled)
C3_REF = 1.6238692058589017           # run C3 (N = 80)
RHO_KINDS = ("c0", "c05", "c1", "max")


# ------------------------------------------------------------------------------------------------ paths
def load_path(key, fname=RESULTS_10C):
    """(t list, A list, dp_value) of a stored cheapest path of arm 10c."""
    with open(fname) as fh:
        res = json.load(fh)
    for r in res["runs"]:
        if r.get("key") == key:
            ts = [float(x) for x in r["path_t"]]
            As = [min(float(x), PI) for x in r["path_a"]]     # A(0) = pi exactly (the grid's top is A_TOP)
            return ts, As, float(r["dp_value"])
    raise KeyError(key)


def table_fn(ts, vals):
    """Piecewise-linear interpolation of (ts, vals); exact at the table points."""
    if len(ts) != len(vals) or len(ts) < 2 or any(b <= a for a, b in zip(ts, ts[1:])):
        raise ValueError("bad table")

    def f(t):
        if t <= ts[0]:
            return vals[0]
        if t >= ts[-1]:
            return vals[-1]
        i = bisect.bisect_right(ts, t) - 1
        if t == ts[i]:
            return vals[i]
        s = (t - ts[i]) / (ts[i + 1] - ts[i])
        return vals[i] + s * (vals[i + 1] - vals[i])
    return f


def rho_fn(kind, A_fn):
    def cap(t):
        return math.sqrt(max(A_fn(t), 0.0) / PI)
    if kind == "c0":
        return lambda t: min(1.0 - t, cap(t))
    if kind == "c05":
        return lambda t: min(1.0 - t + 0.5 * t * (1.0 - t), cap(t))
    if kind == "c1":
        return lambda t: min(1.0 - t * t, cap(t))
    if kind == "max":
        return lambda t: min(1.0, cap(t))
    raise ValueError(kind)


def ceiling_A(t):
    return PI * (1.0 - t)


def cone_A(t):
    return PI * (1.0 - t) ** 2


def line_rho(t):
    return 1.0 - t


# ------------------------------------------------------------------------------------------------ charges
def cell_args(A_fn, r_fn, N, k):
    """The cell data of arm13a3_coupled.path_cell for an arbitrary (A, rho) path (same arithmetic)."""
    t0, t1 = k / float(N), (k + 1) / float(N)
    anchors = [(0.0, 1.0)]
    slope = 0.0
    if k >= 1:
        tm = (k - 1) / float(N)
        anchors += [(tm, r_fn(tm)), (t0, r_fn(t0))]
        slope = (r_fn(tm) - r_fn(t0)) * N
    A0, A1 = A_fn(t0), A_fn(t1)
    r0, r1 = r_fn(t0), r_fn(t1)
    return t0, t1, A1, A0, A0 - A1, A0 - A1, min(r0, r1), r0, slope, anchors


def charge_2d(t0, t1, A0, A1, U=L.elementary_U):
    """The two-dimensional coupled cell charge with the true drop: dt w^3 / min(U(A0), t1 w + 2 A0)^2."""
    dt = t1 - t0
    w = (A0 - A1) / dt
    if w <= 0.0:
        return 0.0
    den = min(U(A0), t1 * w + 2.0 * A0)
    return dt * w ** 3 / den ** 2


def continuum_2d(A_fn, n=20000, U=L.elementary_U):
    """Midpoint quadrature of int_0^1 w^3 / min(U(A), t w + 2A)^2 dt (a number, not a bound)."""
    s = 0.0
    for m in range(n):
        ta, tb = m / float(n), (m + 1) / float(n)
        w = (A_fn(ta) - A_fn(tb)) * n
        if w <= 0.0:
            continue
        tm = 0.5 * (ta + tb)
        Am = 0.5 * (A_fn(ta) + A_fn(tb))
        den = min(U(Am), tm * w + 2.0 * Am)
        s += w ** 3 / den ** 2 / n
    return s


def concavity_defect(r_fn, N):
    """Largest second difference r(t_(k-1)) - 2 r(t_k) + r(t_(k+1)) on the grid (<= 0 for a concave profile)."""
    vals = [r_fn(k / float(N)) for k in range(N + 1)]
    return max(vals[k - 1] - 2.0 * vals[k] + vals[k + 1] for k in range(1, N))


def run_path(A_fn, r_fn, N, settings=MAIN, truth_cell=None):
    cells = []
    t_start = time.time()
    for k in range(N):
        args = cell_args(A_fn, r_fn, N, k)
        Pmin, Pmax = D.free_range(args[6], args[3])
        val, bk, bl = C.cell_bound_c(*args, DENSE, Pmin, Pmax, lam_abs=C.LAMBDAS_ABS, lam_rel=C.LAMBDAS_REL,
                                     nP=settings["nP"], n_sub=settings["n_sub"], nq=settings["nq"])
        two = charge_2d(args[0], args[1], args[3], args[2])
        cell = {"k": k, "t0": args[0], "t1": args[1], "A0": args[3], "A1": args[2], "rho0": args[7],
                "rho1": args[6], "inradius": val, "two_d": two, "combined": max(val, two),
                "best_kappa": bk, "best_lambda": bl}
        if truth_cell is not None:
            cell["truth"] = truth_cell(args[0], args[1])
        cells.append(cell)
    out = {"N": N, "settings": settings, "seconds": round(time.time() - t_start, 1),
           "inradius": sum(c["inradius"] for c in cells),
           "two_d": sum(c["two_d"] for c in cells),
           "combined": sum(c["combined"] for c in cells),
           "all_finite": all(math.isfinite(c["inradius"]) for c in cells),
           "cells_inradius_wins": sum(1 for c in cells if c["inradius"] > c["two_d"]),
           "concavity_defect": concavity_defect(r_fn, N) if N >= 2 else 0.0,
           "cells": cells}
    out["gain"] = out["combined"] - out["two_d"]
    if truth_cell is not None:
        out["max_excess_over_truth"] = max(c["inradius"] - c["truth"] for c in cells)
    return out


# ------------------------------------------------------------------------------------------------ plan
def plan(quick=False):
    """(tag, path, rho kind, N); cheapest and gating runs first."""
    if quick:
        return [("H8", "ceiling", "line", 8), ("K8", "cone", "line", 8), ("E10", "Aelem", "c0", 10),
                ("E10max", "Aelem", "max", 10), ("B10", "Abog", "c0", 10)]
    out = [("H40", "ceiling", "line", 40), ("H80", "ceiling", "line", 80), ("K25", "cone", "line", 25),
           ("H25", "ceiling", "line", 25), ("H50", "ceiling", "line", 50), ("H100", "ceiling", "line", 100),
           ("E25", "Aelem", "c0", 25), ("E50", "Aelem", "c0", 50), ("E100", "Aelem", "c0", 100)]
    for kind in ("c05", "c1", "max"):
        out += [("E50" + kind, "Aelem", kind, 50), ("E100" + kind, "Aelem", kind, 100)]
    out += [("B50", "Abog", "c0", 50), ("B100", "Abog", "c0", 100)]
    return out


def summarise(res, quick):
    runs = res["runs"]
    tot = {t: r["combined"] for t, r in runs.items()}
    inr = {t: r["inradius"] for t, r in runs.items()}
    if quick:
        return {"quick": True, "inradius": inr, "combined": tot}
    gates = {}
    if "H40" in runs:
        gates["P1_H40_reproduces_C2"] = abs(inr["H40"] - C2_REF) <= 1e-9
    if "H80" in runs:
        gates["P1_H80_reproduces_C3"] = abs(inr["H80"] - C3_REF) <= 1e-9
    controls = [t for t in runs if t[0] in ("H", "K")]
    if "K25" in runs:
        gates["P2_controls_sound"] = all(runs[t]["all_finite"] and runs[t]["max_excess_over_truth"] <= 1e-9
                                         for t in controls)
    if "Aelem" in res["paths"]:
        jc = res["paths"]["Aelem"]["continuum_2d"]
        gates["P3_Aelem_read_right"] = bool(res["paths"]["Aelem"]["dp_value"] - 0.02 <= jc <= 1.50)
    gain = {t: r["gain"] for t, r in runs.items()}
    out = {"gates": gates, "gates_ok": all(gates.values()) if gates else False, "inradius": inr,
           "two_d": {t: r["two_d"] for t, r in runs.items()}, "combined": tot, "gain": gain,
           "paths": {k: {kk: v for kk, v in p.items() if kk != "table"} for k, p in res["paths"].items()}}
    fam = {}
    for N in (50, 100):
        vals = [(gain[t], t) for t in gain if t.startswith("E%d" % N) and (t == "E%d" % N or t[len("E%d" % N):]
                                                                           in RHO_KINDS)]
        if len(vals) == 4:
            fam[N] = min(vals)
    if 100 in fam:
        g = fam[100][0]
        out["Gmin_100"], out["Gmin_100_rho"] = g, fam[100][1]
        out["outcome"] = "dead" if g < 0.01 else ("alive" if g >= 0.03 else "unclear")
    if 50 in fam:
        out["Gmin_50"], out["Gmin_50_rho"] = fam[50][0], fam[50][1]
    preds = {}
    if "H100" in gain:
        preds["PP1_hull_gain_100_ge_0_05"] = gain["H100"] >= 0.05
    if "E100" in runs:
        preds["PP2_Aelem_c0_inradius_100_above_two_d"] = runs["E100"]["inradius"] > runs["E100"]["two_d"]
    if "Gmin_100" in out:
        preds["PP3_Gmin_100_below_0_01"] = out["Gmin_100"] < 0.01
    if all(t in inr for t in ("E25", "E50", "E100")):
        preds["PP4_Aelem_c0_increasing"] = inr["E25"] < inr["E50"] < inr["E100"]
    out["predictions"] = preds
    return out


def main(argv):
    if len(argv) < 2:
        print("usage: arm13p_path.py OUT_DIR [quick]")
        return 2
    out_dir = argv[1]
    quick = len(argv) > 2 and argv[2] == "quick"
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    paths = {"ceiling": {"A": ceiling_A, "truth": A13.PATHS["ceiling"]["truth_cell"]},
             "cone": {"A": cone_A, "truth": A13.PATHS["cone"]["truth_cell"]}}
    meta = {}
    for name, key in (("Aelem", KEY_ELEM), ("Abog", KEY_BOG)):
        ts, As, dpv = load_path(key)
        f = table_fn(ts, As)
        paths[name] = {"A": f, "truth": None}
        meta[name] = {"key": key, "dp_value": dpv, "continuum_2d": continuum_2d(f),
                      "points": len(ts), "A_half": f(0.5), "table": [ts, As]}
        print("PATHINFO %s key=%s dp=%.12f continuum_2d=%.9f A(0.5)=%.6f" % (name, key, dpv,
                                                                            meta[name]["continuum_2d"], f(0.5)))
    for name in ("ceiling", "cone"):
        meta[name] = {"continuum_2d": continuum_2d(paths[name]["A"])}
        print("PATHINFO %s continuum_2d=%.9f" % (name, meta[name]["continuum_2d"]))
    sys.stdout.flush()
    res = {"study": "newton-tall-bodies arm 13p, pre-registered in PREREG-ARM13P.md",
           "constants": {"C2_REF": C2_REF, "C3_REF": C3_REF, "main": MAIN, "n_kappas": len(DENSE),
                         "n_lambdas_abs": len(C.LAMBDAS_ABS), "lambdas_rel": C.LAMBDAS_REL},
           "paths": meta, "runs": {}}
    for tag, pname, rkind, N in plan(quick):
        A_fn = paths[pname]["A"]
        r_fn = line_rho if rkind == "line" else rho_fn(rkind, A_fn)
        r = run_path(A_fn, r_fn, N, MAIN, paths[pname]["truth"])
        r.update({"path": pname, "rho": rkind})
        res["runs"][tag] = r
        extra = (" max_excess_over_truth=%.3e" % r["max_excess_over_truth"]) if "max_excess_over_truth" in r else ""
        print("RUN %s path=%s rho=%s N=%d inradius=%.9f two_d=%.9f combined=%.9f gain=%.9f wins=%d/%d "
              "finite=%s concavity_defect=%.2e%s seconds=%.0f"
              % (tag, pname, rkind, N, r["inradius"], r["two_d"], r["combined"], r["gain"],
                 r["cells_inradius_wins"], N, r["all_finite"], r["concavity_defect"], extra, r["seconds"]))
        sys.stdout.flush()
        res["summary"] = summarise(res, quick)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"], sort_keys=True, default=str))
    if quick:
        return 0
    return 0 if res["summary"].get("gates_ok") else 3


def _dump(out_dir, res):
    path = os.path.join(out_dir, "arm13p_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
