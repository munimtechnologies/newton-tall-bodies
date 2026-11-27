# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 4 of newton-tall-bodies (pre-registered in PREREG-STRADDLE.md before any output).

1. S1: test the hand expansion dJ_s = c2 d^2 + c3 d^3 + O(d^4) against 50-digit values.
2. Straddle alone: grid scan + polish over (d, delta), 50-digit value, interval enclosure,
   two independent cross-checks (newton_hull.py, verify_poly.py) on the test body
   conv(disk U {(+-a, 0, 1)}), whose structure near (0, +-1) is that of the LZ body.
3. Combined: arm-3 tangent-plane chains on [T_LO, pi/2 - d] plus the straddle,
   J = J_LZ + 4 dJ_chain + 2 dJ_s, for n = 1..16 chain intervals.
Needs conefix.py, job_conefix.py (commit ade9c6a), newton_hull.py and verify_poly.py.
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
import job_conefix as jc
import straddle as st

N_LIST = [1, 2, 3, 4, 6, 8, 12, 16]
S1_Y = (0.90, 0.95, 0.98)
S1_D = (0.0005, 0.001, 0.002)


def dump(path, obj):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(path + ".tmp", path)


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_straddle"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest.txt"), "w") as fh:
        fh.write(buf.getvalue())
    print(buf.getvalue(), flush=True)
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok": res.wasSuccessful()}


# ---------------------------------------------------------------------------
# S1: hand expansion
# ---------------------------------------------------------------------------
def s1_expansion():
    import mpmath
    mpmath.mp.dps = 50
    rows, ok = [], True
    for y in S1_Y:
        delta = 1.0 - y
        yy = 1.0 - delta                      # the y actually used (binary)
        vals = [mpmath.mpf(st.mp_value(d, delta)) / mpmath.mpf(d) ** 2 for d in S1_D]
        # fit dJ/d^2 = alpha + beta d + gamma d^2 exactly through the three points
        D = [mpmath.mpf(d) for d in S1_D]
        A = mpmath.matrix([[1, x, x * x] for x in D])
        coef = mpmath.lu_solve(A, mpmath.matrix(vals))
        alpha, beta = float(coef[0]), float(coef[1])
        c2, c3 = st.c2_coef(yy), st.c3_coef(yy)
        rel2 = abs(alpha - c2) / abs(c2)
        rel3 = abs(beta - c3) / abs(c3)
        good = rel2 <= 1e-3 and rel3 <= 0.02
        ok = ok and good
        rows.append({"y": yy, "c2_predicted": c2, "c2_fitted": alpha, "c2_rel_err": rel2,
                     "c3_predicted": c3, "c3_fitted": beta, "c3_rel_err": rel3,
                     "dJ_over_d2": [float(v) for v in vals], "d": list(S1_D), "pass": good})
    return {"rows": rows, "verdict": "pass" if ok else "fail",
            "rule": "for each y: |alpha - c2| <= 1e-3 |c2| and |beta - c3| <= 0.02 |c3|"}


# ---------------------------------------------------------------------------
# straddle alone
# ---------------------------------------------------------------------------
def scan_straddle():
    dg = np.linspace(0.002, st.D_MAX, 140)
    lg = np.geomspace(1e-5, 0.6, 160)
    Dg, Lg = np.meshgrid(dg, lg, indexing="ij")
    ok = (1.0 - Lg) > cf.A_LZ * np.tan(Dg) + 1e-3
    V = np.where(ok, st.straddle_float(Dg, Lg), np.inf)
    i, j = np.unravel_index(np.argmin(V), V.shape)
    # sign map summary: fraction of valid grid points with dJ_s < 0
    neg = float(np.mean(V[ok] < 0))
    return float(dg[i]), float(lg[j]), float(V[i, j]), neg


def delta_limit(d):
    return min(1.0 - cf.A_LZ * math.tan(d), 1.0 - st.Y_MIN) - 1e-6


def _sig(v):
    return 1.0 / (1.0 + math.exp(-min(max(float(v), -50.0), 50.0)))


def dec2(u):
    d = st.D_MIN + (st.D_MAX - st.D_MIN) * _sig(u[0])
    delta = delta_limit(d) * _sig(u[1])
    return d, delta


def enc2(d, delta):
    p = (d - st.D_MIN) / (st.D_MAX - st.D_MIN)
    lim = delta_limit(d)
    q = delta / lim
    p, q = min(max(p, 1e-9), 1 - 1e-9), min(max(q, 1e-12), 1 - 1e-9)
    return [math.log(p / (1 - p)), math.log(q / (1 - q))]


def polish_straddle(d0, l0):
    def f(u):
        d, dl = dec2(u)
        v = st.straddle_float(d, dl)
        return v if np.isfinite(v) else 1.0
    res = minimize(f, enc2(d0, l0), method="Nelder-Mead",
                   options={"xatol": 1e-12, "fatol": 1e-20, "maxiter": 20000, "maxfev": 40000})
    d, dl = dec2(res.x)
    return d, dl, float(res.fun)


# ---------------------------------------------------------------------------
# combined: chain + straddle
# ---------------------------------------------------------------------------
def combined_unpack(x, n):
    d, delta = dec2(x[:2])
    t, frac, cfrac = jc.unpack(np.asarray(x[2:], dtype=float), n, lo=cf.T_LO, hi=math.pi / 2 - d)
    return d, delta, t, frac, cfrac


def combined_objective(x, n):
    d, delta, t, frac, cfrac = combined_unpack(x, n)
    v = 4.0 * cf.delta_vec(t, frac, cfrac=cfrac) + 2.0 * st.straddle_float(d, delta)
    return v if np.isfinite(v) else 1.0


def combined_optimise(x0, n, time_limit):
    t0 = time.time()
    best = {"f": combined_objective(x0, n), "x": np.array(x0, dtype=float)}

    class _Stop(Exception):
        pass

    def fun(x):
        f = combined_objective(x, n)
        if f < best["f"]:
            best["f"], best["x"] = f, x.copy()
        if time.time() - t0 > time_limit:
            raise _Stop()
        g = np.empty_like(x)
        for k in range(len(x)):
            xp = x.copy(); xp[k] += 1e-6
            xm = x.copy(); xm[k] -= 1e-6
            g[k] = (combined_objective(xp, n) - combined_objective(xm, n)) / 2e-6
        return f, g

    bounds = [(-25, 25), (-25, 25)] + [(-jc.Y_BOUND, jc.Y_BOUND)] * (n + 2) + [(-jc.Z_BOUND, jc.Z_BOUND)] * n
    try:
        minimize(fun, np.array(x0, dtype=float), jac=True, method="L-BFGS-B", bounds=bounds,
                 options={"maxiter": 20000, "maxfun": 40000, "ftol": 1e-20, "gtol": 1e-14, "maxcor": 30})
    except _Stop:
        pass
    return best["x"], best["f"], round(time.time() - t0, 1)


def combined_starts(n, d_s, l_s, prev, z0b):
    out = []
    for label, d, dl in (("straddle optimum", d_s, l_s), ("small straddle", 0.02, 0.05)):
        hi = math.pi / 2 - d
        lo_t = max(z0b, cf.T_LO + 1e-3)
        if lo_t > hi - 0.01:
            lo_t = cf.T_LO + 1e-3
        for z in (0.0, 3.0):
            t = np.linspace(lo_t, hi - 1e-3, n + 1)
            x = enc2(d, dl) + list(jc.pack(t, np.full(n, 1 / (1 + math.exp(-z))), lo=cf.T_LO, hi=hi))
            out.append((f"{label} + uniform chain z={z}", x))
    if prev is not None:
        xp, npv = prev
        d, dl, tp, fp, _ = combined_unpack(xp, npv)
        k = np.linspace(0, npv, n + 1)
        t = np.interp(k, np.arange(npv + 1), tp)
        mid = (np.arange(n) + 0.5) * npv / n - 0.5
        f = np.interp(mid, np.arange(npv), fp)
        out.append(("interpolated from previous n",
                    enc2(d, dl) + list(jc.pack(t, f, lo=cf.T_LO, hi=math.pi / 2 - d))))
    return out


# ---------------------------------------------------------------------------
# independent cross-checks on the test body conv(disk U {(+-a, 0, 1)})
# ---------------------------------------------------------------------------
def cross_checks(d, delta, t=None, s=None, a=cf.A_LZ, exact_change=None):
    out = {}
    chain = cf.chain_points(t, s, a) if t is not None else []
    _, y, h = st.straddle_point(d, delta, a)
    if exact_change is None:
        exact_change = 2 * float(st.mp_value(d, delta))
        if t is not None:
            exact_change += 4 * float(cf.mp_value(t, s))
    try:
        import newton_hull as nh
        prob = nh.Problem(k=2, delta=0.0, H=1.0)
        base = np.array([[a, 0.0, 1.0]])
        params = np.array([[a, 0.0, 1.0]] + [[math.hypot(px, py), math.atan2(py, px), ph] for px, py, ph in chain]
                          + [[y, math.pi / 2, h]])
        v0, v1 = prob.value(base), prob.value(params)
        out["newton_hull"] = {"base": v0, "base_minus_exact": v0 - st.test_body_base_value(a),
                              "change": v1 - v0, "closed_form_change": exact_change,
                              "diff": (v1 - v0) - exact_change}
    except Exception as exc:
        out["newton_hull"] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
    try:
        import verify_poly as vp
        base_pts = [[a, 0.0, 1.0], [-a, 0.0, 1.0]]
        new_pts = base_pts + [list(p) for p in st.body_points(d, delta, chain, a)]
        c0 = vp.check(np.array(base_pts), 0.0)
        c1 = vp.check(np.array(new_pts), 0.0)
        out["verify_poly"] = {"base": c0["value"], "base_minus_exact": c0["value"] - st.test_body_base_value(a),
                              "change": c1["value"] - c0["value"], "closed_form_change": exact_change,
                              "diff": (c1["value"] - c0["value"]) - exact_change}
    except Exception as exc:
        out["verify_poly"] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
    return out


def checks_pass(cc):
    nh, vp = cc.get("newton_hull", {}), cc.get("verify_poly", {})
    nh_ok = "diff" in nh and abs(nh["diff"]) <= 1e-11
    vp_ok = "diff" in vp and abs(vp["diff"]) <= 1e-8 + 1e-3 * abs(vp["closed_form_change"])
    return nh_ok, vp_ok


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--seconds-per-start", type=float, default=60.0)
    ap.add_argument("--n-max", type=int, default=max(N_LIST))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    T0 = time.time()
    z0b = jc.z0_boundary()
    res_path = os.path.join(args.out_dir, "straddle_results.json")
    out = {"study": "newton-tall-bodies arm 4 (straddle), pre-registered in PREREG-STRADDLE.md "
                    "(job newton-straddle-v1)",
           "reference": {"J_LZ": cf.J_LZ, "a": cf.A_LZ, "eps_LZ": cf.EPS_LZ, "D_MAX": st.D_MAX,
                         "T_LO": cf.T_LO, "z0_sign_change_angle": z0b},
           "unittest": None, "S1": None, "straddle": {}, "combined": [], "grading": {}}
    try:
        out["unittest"] = run_tests(args.out_dir)
    except Exception as exc:
        out["unittest"] = {"ok": False, "error": repr(exc)}
    dump(res_path, out)

    try:
        out["S1"] = s1_expansion()
    except Exception as exc:
        out["S1"] = {"verdict": "fail", "error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
    print("S1:", json.dumps(out["S1"], indent=1, default=str), flush=True)
    dump(res_path, out)

    # straddle alone
    sr = out["straddle"]
    try:
        d0, l0, v0, neg = scan_straddle()
        d, dl, vf = polish_straddle(d0, l0)
        _, y, h = st.straddle_point(d, dl)
        sr.update({"grid_best": {"d": d0, "delta": l0, "two_dJ": 2 * v0}, "grid_fraction_negative": neg,
                   "d": d, "delta": dl, "y": y, "h": h, "two_dJ_float": 2 * vf,
                   "dJ_mp50": str(st.mp_value(d, dl)), "two_dJ": 2 * float(st.mp_value(d, dl)),
                   "validity": st.validity_float(d, dl)})
        sr["J_new"] = cf.J_LZ + sr["two_dJ"]
        sr["interval"] = st.interval_straddle(d, dl)
        sr["cross_checks"] = cross_checks(d, dl)
    except Exception as exc:
        sr["error"] = f"{type(exc).__name__}: {exc}"
        sr["traceback"] = traceback.format_exc()
    print("straddle:", json.dumps({k: v for k, v in sr.items() if k != "cross_checks"}, default=str), flush=True)
    dump(res_path, out)

    # combined
    best = None
    prev = None
    for n in [m for m in N_LIST if m <= args.n_max]:
        rec = {"n": n, "starts": []}
        try:
            cand = None
            for label, x0 in combined_starts(n, sr.get("d", 0.05), sr.get("delta", 0.05), prev, z0b):
                x, f, secs = combined_optimise(x0, n, args.seconds_per_start)
                d, dl, t, frac, _ = combined_unpack(x, n)
                s = cf.abs_s(t, frac)
                total = 4 * float(cf.mp_value(t, s)) + 2 * float(st.mp_value(d, dl))
                rec["starts"].append({"start": label, "total_float": f, "total_mp50": total, "seconds": secs})
                if cand is None or total < cand[1]:
                    cand = (x, total, label)
            x = cand[0]
            d, dl, t, frac, cfrac = combined_unpack(x, n)
            s = cf.abs_s(t, frac)
            dj_c, dj_s = float(cf.mp_value(t, s)), float(st.mp_value(d, dl))
            vc = cf.validity_float(t, s, t_hi=math.pi / 2 - d)
            vs = st.validity_float(d, dl)
            rec.update({"best_start": cand[2], "d": d, "delta": dl, "t": [float(v) for v in t],
                        "frac": [float(v) for v in frac], "s": [float(v) for v in s],
                        "dJ_chain": dj_c, "dJ_straddle": dj_s, "four_dJ_chain": 4 * dj_c,
                        "two_dJ_straddle": 2 * dj_s, "total": 4 * dj_c + 2 * dj_s,
                        "J_new": cf.J_LZ + 4 * dj_c + 2 * dj_s,
                        "chain_points": cf.chain_points(t, s), "straddle_point": st.straddle_point(d, dl),
                        "validity_chain": vc, "validity_straddle": vs})
            prev = (x, n)
            if vc["ok"] and vs["ok"]:
                ic = cf.interval_enclosure(rec["t"], rec["s"])
                is_ = st.interval_straddle(d, dl)
                end_ok = st.chain_end_ok(rec["t"][-1], d)
                up = 4 * float(ic["dJ_upper"]) + 2 * float(is_["dJ_upper"]) + 1e-18
                rec["interval"] = {"chain": ic, "straddle": is_, "chain_end_le_pi2_minus_d": end_ok,
                                   "total_upper": up,
                                   "ok": bool(ic["checks"]["ok"] and is_["checks"]["ok"] and end_ok)}
                if rec["interval"]["ok"] and (best is None or rec["total"] < best["total"]):
                    best = rec
        except Exception as exc:
            rec["error"] = f"{type(exc).__name__}: {exc}"
            rec["traceback"] = traceback.format_exc()
        out["combined"].append(rec)
        print(f"n={n} total={rec.get('total')} chain={rec.get('four_dJ_chain')} straddle={rec.get('two_dJ_straddle')} "
              f"d={rec.get('d')} upper={rec.get('interval', {}).get('total_upper')}", flush=True)
        dump(res_path, out)

    if best is not None:
        try:
            best["cross_checks"] = cross_checks(best["d"], best["delta"], best["t"], best["s"],
                                                exact_change=best["total"])
        except Exception as exc:
            best["cross_checks"] = {"error": repr(exc)}
        dump(res_path, out)

    # body file
    bodies = {}
    if "d" in sr:
        bodies["straddle_only"] = {"points_concave": st.body_points(sr["d"], sr["delta"]),
                                   "d": sr["d"], "delta": sr["delta"], "J_inf_new": sr.get("J_new"),
                                   "interval": sr.get("interval")}
    if best is not None:
        bodies["combined"] = {"n_per_conical_part": best["n"], "d": best["d"], "delta": best["delta"],
                              "t": best["t"], "s": best["s"],
                              "points_concave": st.body_points(best["d"], best["delta"], best["chain_points"]),
                              "J_inf_new": best["J_new"], "total_upper": best["interval"]["total_upper"]}
    for b in bodies.values():
        b["points_lwz_convex"] = [(x, y, -z) for x, y, z in b["points_concave"]]
    dump(os.path.join(args.out_dir, "best_body_straddle.json"),
         {"description": "Improved body = conv(Lokutsievskiy-Zelikin body U these points). Concave "
                         "convention (x, y, height): base disk at height 0, LZ ridge at height 1; LWZ "
                         "convex convention (x, y, -height). Exact inputs d, delta (straddle) and t, s "
                         "(arm-3 chains on the cone with apex (a, 0, 1)).",
          "a": cf.A_LZ, "J_LZ": cf.J_LZ, "bodies": bodies})

    # grading
    g = out["grading"]
    g["S0_tests"] = {"verdict": "pass" if (out["unittest"] or {}).get("ok") else "fail"}
    g["S1_expansion"] = {"verdict": (out["S1"] or {}).get("verdict")}
    if "interval" in sr:
        nh_ok, vp_ok = checks_pass(sr.get("cross_checks", {}))
        ok = (sr["interval"]["checks"]["ok"] and sr["validity"]["ok"]
              and 2 * float(sr["interval"]["dJ_upper"]) <= -1e-6)
        g["S2_straddle_rigorous_gain"] = {"two_dJ": sr["two_dJ"], "two_dJ_upper": 2 * float(sr["interval"]["dJ_upper"]),
                                          "J_new": sr["J_new"], "d": sr["d"], "y": sr["y"], "h": sr["h"],
                                          "verdict": "pass" if ok else "fail"}
        g["S3_straddle_cross_checks"] = {"newton_hull_ok": nh_ok, "verify_poly_ok": vp_ok,
                                         "verdict": "pass" if (nh_ok and vp_ok) else "fail"}
    if best is not None:
        nh_ok, vp_ok = checks_pass(best.get("cross_checks", {}))
        g["S4_combined"] = {"n": best["n"], "total": best["total"], "total_upper": best["interval"]["total_upper"],
                            "four_dJ_chain": best["four_dJ_chain"], "two_dJ_straddle": best["two_dJ_straddle"],
                            "J_new": best["J_new"], "newton_hull_ok": nh_ok, "verify_poly_ok": vp_ok,
                            "verdict": "pass" if (best["interval"]["total_upper"] <= -1e-6 and nh_ok and vp_ok)
                            else "fail",
                            "series": [(c["n"], c.get("total")) for c in out["combined"]]}
    out["elapsed_s"] = round(time.time() - T0, 1)
    dump(res_path, out)
    print(json.dumps(g, indent=1, default=str))


if __name__ == "__main__":
    main()
