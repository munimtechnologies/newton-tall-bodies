# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 5 "threshold" (PREREG-THRESHOLD.md + ADDENDUM-THRESHOLD-1.md): for which ridge
half-lengths a does the cone / flat-face junction of an LZ-type body admit the straddle
improvement?

The straddle (straddle.py, PREREG-STRADDLE.md) is a local construction at the rim point
N = (0, 1) of a body whose top ridge ends at P0 = (+-a, 0, 1), with cones from P0 over the
rim next to N and the flat face z = 1 - y between them. Its hand expansion,

    dJ_s = c2 d^2 + c3 d^3 + O(d^4),  c2 = a delta (3 a^2 / y - 1),
    c3 -> (2/3)(3 a^2 - 1) as delta -> 0,

says that both the second-order and the third-order gain switch off at the same value
a = 1/sqrt(3). This job tests that, for a in a grid around 1/sqrt(3):

  T0  test_threshold passes;
  T1  the expansion coefficients, fitted from 50-digit values, match c2 and c3 for every
      a in T1_A and y in T1_Y (so the a-dependence of the hand expansion is right);
  T2  for every a in T2_A: the best straddle (grid + Nelder-Mead) and a rigorous interval
      enclosure (60 digits, point apex a) of its gain.

Added by ADDENDUM-THRESHOLD-1.md (written before this job had run anywhere):

  T3  the regime delta = lambda d^2 that PREREG-THRESHOLD.md left unanalysed:
      dJ_s / d^3 -> K(lambda) = 2 a^2 - 2/3 + (2 lambda/5 + 1/7)/(lambda + 1/2)^2 (regime.py),
      fitted from 80-digit values for every a in T3_A and lambda in T3_L. Its own unit
      tests (test_regime.py) are run and reported as T3_tests, separately from T0.

Only numpy, scipy and mpmath are needed (no torch).

Usage: python job_threshold.py --out-dir OUT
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
from scipy.optimize import minimize

import conefix as cf
import straddle as st
import regime as rg

A_CRIT = 1.0 / math.sqrt(3.0)
T1_A = [0.45, 0.50, cf.A_LZ, 0.56, 0.57, A_CRIT, 0.585, 0.60, 0.65]
T1_Y = [0.90, 0.95, 0.98]
T1_D = [0.0005, 0.001, 0.002]
T2_A = sorted(set([round(0.50 + 0.005 * k, 3) for k in range(31)]
                  + [cf.A_LZ, A_CRIT - 0.002, A_CRIT, A_CRIT + 0.002]))
# T3 (ADDENDUM-THRESHOLD-1.md): dyadic d and lambda, so delta = lambda d^2 is exact in binary
T3_A = [0.50, cf.A_LZ, A_CRIT, 0.60]
T3_L = [0.0625, 0.25, 1.0, 3.0, 10.0]
T3_D = [2.0 ** -11, 2.0 ** -10, 2.0 ** -9]


def dump(path, obj):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(path + ".tmp", path)


def run_tests(out_dir, module="test_threshold", fname="unittest.txt"):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames([module])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, fname), "w") as fh:
        fh.write(buf.getvalue())
    print(buf.getvalue(), flush=True)
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped),
            "ok_no_skips": bool(res.wasSuccessful() and len(res.skipped) == 0)}


# ---------------------------------------------------------------------------
# T1: the a-dependence of the hand expansion
# ---------------------------------------------------------------------------
def t1_expansion():
    import mpmath
    rows, ok = [], True
    for a in T1_A:
        for y in T1_Y:
            delta = 1.0 - y
            yy = 1.0 - delta
            mpmath.mp.dps = 50
            vals = [mpmath.mpf(st.mp_value(d, delta, a=a)) / mpmath.mpf(d) ** 2 for d in T1_D]
            mpmath.mp.dps = 50
            D = [mpmath.mpf(d) for d in T1_D]
            A = mpmath.matrix([[1, x, x * x] for x in D])
            coef = mpmath.lu_solve(A, mpmath.matrix(vals))
            alpha, beta = float(coef[0]), float(coef[1])
            c2, c3 = st.c2_coef(yy, a=a), st.c3_coef(yy, a=a)
            good2 = abs(alpha - c2) <= 1e-3 * abs(c2) + 1e-7
            good3 = abs(beta - c3) <= 0.02 * abs(c3) + 2e-4
            ok = ok and good2 and good3
            rows.append({"a": a, "y": yy, "c2_predicted": c2, "c2_fitted": alpha,
                         "c3_predicted": c3, "c3_fitted": beta,
                         "c2_negative": c2 < 0, "pass": bool(good2 and good3)})
            print(f"T1 a={a:.6f} y={yy:.2f} c2={c2:+.6e} fit={alpha:+.6e} "
                  f"c3={c3:+.6e} fit={beta:+.6e} pass={good2 and good3}", flush=True)
    return {"rows": rows, "verdict": "pass" if ok else "fail",
            "rule": "for each (a, y): |alpha - c2| <= 1e-3 |c2| + 1e-7 and "
                    "|beta - c3| <= 0.02 |c3| + 2e-4"}


# ---------------------------------------------------------------------------
# T3: the regime delta = lambda d^2 (ADDENDUM-THRESHOLD-1.md)
# ---------------------------------------------------------------------------
def t3_regime():
    import mpmath
    rows, ok = [], True
    for a in T3_A:
        for lam in T3_L:
            vals = []
            for d in T3_D:
                delta = lam * d * d                      # exact: dyadic times power of 2
                v = st.mp_value(d, delta, a=a, dps=80)   # sets mp.dps = 80
                vals.append(mpmath.mpf(v) / mpmath.mpf(d) ** 3)
            mpmath.mp.dps = 80
            D = [mpmath.mpf(d) for d in T3_D]
            A = mpmath.matrix([[1, x, x * x] for x in D])
            coef = mpmath.lu_solve(A, mpmath.matrix(vals))
            K_fit, kappa = float(coef[0]), float(coef[1])
            K_pred = float(rg.K_coef_mp(lam, a))
            good = abs(K_fit - K_pred) <= 1e-3 * abs(K_pred) + 1e-5
            ok = ok and good
            rows.append({"a": a, "lambda": lam, "K_predicted": K_pred, "K_fitted": K_fit,
                         "next_coefficient_fitted": kappa,
                         "K_without_g": 2 * a * a - 2.0 / 3, "pass": bool(good)})
            print(f"T3 a={a:.6f} lambda={lam:g} K={K_pred:+.8e} fit={K_fit:+.8e} "
                  f"kappa={kappa:+.4e} pass={good}", flush=True)
    return {"rows": rows, "verdict": "pass" if ok else "fail",
            "rule": "for each (a, lambda): |K_fit - K(lambda)| <= 1e-3 |K| + 1e-5, "
                    "K_fit from an exact quadratic fit of dJ_s/d^3 at d = 2^-11, 2^-10, 2^-9 "
                    "(80 digits)",
            "lambda_star": {repr(a): rg.lambda_star(a) for a in T3_A}}


# ---------------------------------------------------------------------------
# T2: best straddle for each a
# ---------------------------------------------------------------------------
def valid_mask(D, L, a):
    y = 1.0 - L
    h = (L + 2.0 * y * np.sin(0.5 * D) ** 2) / (1.0 - a * np.sin(D))
    tri = y * np.sin(D) + a * L - 2.0 * a * np.sin(0.5 * D) ** 2
    return (y > a * np.tan(D) + 1e-3) & (y >= st.Y_MIN) & (h < 1.0) & (h > L) & (tri > 0)


def scan(a):
    dg = np.linspace(0.002, st.D_MAX, 140)
    lg = np.geomspace(1e-5, 0.6, 160)
    Dg, Lg = np.meshgrid(dg, lg, indexing="ij")
    ok = valid_mask(Dg, Lg, a)
    with np.errstate(all="ignore"):
        V = np.where(ok, st.straddle_float(Dg, Lg, a), np.inf)
    i, j = np.unravel_index(np.argmin(V), V.shape)
    neg = float(np.mean(V[ok] < 0)) if np.any(ok) else 0.0
    return float(dg[i]), float(lg[j]), float(V[i, j]), neg


def _sig(v):
    return 1.0 / (1.0 + math.exp(-min(max(float(v), -50.0), 50.0)))


def delta_limit(d, a):
    return min(1.0 - a * math.tan(d), 1.0 - st.Y_MIN) - 1e-6


def dec2(u, a):
    d = st.D_MIN + (st.D_MAX - st.D_MIN) * _sig(u[0])
    return d, delta_limit(d, a) * _sig(u[1])


def enc2(d, delta, a):
    p = (d - st.D_MIN) / (st.D_MAX - st.D_MIN)
    q = delta / delta_limit(d, a)
    p, q = min(max(p, 1e-9), 1 - 1e-9), min(max(q, 1e-12), 1 - 1e-9)
    return [math.log(p / (1 - p)), math.log(q / (1 - q))]


def polish(d0, l0, a):
    def f(u):
        d, dl = dec2(u, a)
        if not bool(valid_mask(np.array(d), np.array(dl), a)):
            return 1.0
        v = st.straddle_float(d, dl, a)
        return v if np.isfinite(v) else 1.0
    res = minimize(f, enc2(d0, l0, a), method="Nelder-Mead",
                   options={"xatol": 1e-12, "fatol": 1e-20, "maxiter": 20000, "maxfev": 40000})
    d, dl = dec2(res.x, a)
    return d, dl, float(res.fun)


def t2_one(a):
    import mpmath
    d0, l0, v0, neg = scan(a)
    rec = {"a": a, "three_a2": 3 * a * a, "grid_best": {"d": d0, "delta": l0, "dJ": v0},
           "grid_negative_fraction": neg,
           "B_half_pi": (2.0 / 3.0) * (3 * a * a - 1)}
    d, dl, v = polish(d0, l0, a) if np.isfinite(v0) else (d0, l0, v0)
    if not (np.isfinite(v) and v <= v0):
        d, dl, v = d0, l0, v0
    # asymptotic start: y halfway between 3a^2 and 1, d minimising c2 d^2 + c3 d^3
    if 3 * a * a < 1:
        ya = 0.5 * (3 * a * a + 1.0)
        c2, c3 = st.c2_coef(ya, a=a), st.c3_coef(ya, a=a)
        da = -2.0 * c2 / (3.0 * c3) if c3 > 0 else 0.05
        da = min(max(da, 1.5 * st.D_MIN), 0.2)
        la = 1.0 - ya
        if bool(valid_mask(np.array(da), np.array(la), a)):
            va = float(st.straddle_float(da, la, a))
            rec["asymptotic_start"] = {"d": da, "delta": la, "dJ": va}
            dp, lp, vp = polish(da, la, a)
            for cand in ((da, la, va), (dp, lp, vp)):
                if np.isfinite(cand[2]) and cand[2] < v:
                    d, dl, v = cand
    rec["best"] = {"d": d, "delta": dl, "y": 1.0 - dl, "dJ_float": v,
                   "lambda_at_best": dl / (d * d)}
    if np.isfinite(v):
        mpmath.mp.dps = 50
        rec["best"]["dJ_mp50"] = mpmath.nstr(st.mp_value(d, dl, a=a), 30)
        rec["best"]["validity_float"] = st.validity_float(d, dl, a)
        enc = st.interval_straddle(d, dl, a_lo=a, a_hi=a)
        rec["best"]["interval"] = enc
        rec["rigorous_gain"] = bool(enc["checks"]["ok"] and enc["dJ_upper_is_negative"]
                                    and rec["best"]["validity_float"]["ok"])
        rec["two_dJ_upper"] = mpmath.nstr(2 * mpmath.mpf(enc["dJ_upper"]), 20)
    else:
        rec["rigorous_gain"] = False
    print(f"T2 a={a:.6f} 3a^2={3*a*a:.4f} best dJ_s={v:+.6e} d={d:.5f} y={1-dl:.6f} "
          f"neg_frac={neg:.4f} rigorous_gain={rec['rigorous_gain']}", flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out-threshold")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    T0 = time.time()
    out = {"study": "newton-tall-bodies arm 5, PREREG-THRESHOLD.md + ADDENDUM-THRESHOLD-1.md",
           "A_CRIT": A_CRIT, "A_LZ": cf.A_LZ}
    path = os.path.join(args.out_dir, "threshold_results.json")
    try:
        out["T0_tests"] = run_tests(args.out_dir)
    except Exception:
        out["T0_tests"] = {"error": traceback.format_exc(), "ok_no_skips": False}
    dump(path, out)
    try:
        out["T3_tests"] = run_tests(args.out_dir, "test_regime", "unittest_regime.txt")
    except Exception:
        out["T3_tests"] = {"error": traceback.format_exc(), "ok_no_skips": False}
    dump(path, out)
    try:
        out["T1"] = t1_expansion()
    except Exception:
        out["T1"] = {"error": traceback.format_exc(), "verdict": "fail"}
    dump(path, out)
    try:
        out["T3"] = t3_regime()
    except Exception:
        out["T3"] = {"error": traceback.format_exc(), "verdict": "fail"}
    dump(path, out)
    out["T2"] = []
    for a in T2_A:
        try:
            out["T2"].append(t2_one(a))
        except Exception:
            out["T2"].append({"a": a, "error": traceback.format_exc(), "rigorous_gain": False})
        dump(path, out)
    gain = [r["a"] for r in out["T2"] if r.get("rigorous_gain")]
    nogain = [r["a"] for r in out["T2"] if not r.get("rigorous_gain")]
    below = [r for r in out["T2"] if r["a"] <= 0.57]
    far_above = [r for r in out["T2"] if r["a"] >= A_CRIT + 0.01]
    at_or_above = [r for r in out["T2"] if r["a"] >= A_CRIT]
    out["summary"] = {
        "T0": "pass" if out["T0_tests"].get("ok_no_skips") else "fail",
        "T1": out["T1"].get("verdict"),
        "T3_tests": "pass" if out["T3_tests"].get("ok_no_skips") else "fail",
        "T3": out["T3"].get("verdict"),
        "largest_a_with_rigorous_gain": max(gain) if gain else None,
        "smallest_a_without_gain": min(nogain) if nogain else None,
        "P2_gain_for_every_a_le_0.57": all(r.get("rigorous_gain") for r in below),
        "P3_no_negative_grid_point_for_a_ge_A_CRIT_plus_0.01":
            all((r.get("grid_negative_fraction", 1.0) == 0.0) and not r.get("rigorous_gain")
                for r in far_above),
        "P6_no_negative_grid_point_for_a_ge_A_CRIT":
            all((r.get("grid_negative_fraction", 1.0) == 0.0) and not r.get("rigorous_gain")
                for r in at_or_above),
        "elapsed_s": round(time.time() - T0, 1)}
    dump(path, out)
    print(json.dumps(out["summary"], indent=1), flush=True)


if __name__ == "__main__":
    main()
