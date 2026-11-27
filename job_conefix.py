# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 3 of newton-tall-bodies (pre-registered in PREREG-CONEFIX.md, amended in
AMENDMENT-CONEFIX-1.md before any output existed).

Optimise tangent-plane chains that replace the four conical parts of the
Lokutsievskiy-Zelikin body, evaluate the exact drag change in closed form at 50 digits,
enclose it with interval arithmetic, and cross-check it with two independent evaluators
(newton_hull.py and verify_poly.py) on the pure cone body conv(disk U P0).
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

N_LIST = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]
Y_BOUND = 6.0      # gap logits: smallest/largest gap ratio e^-12 (v1: 12)
Z_BOUND = 20.0     # fraction logits: 1 - frac >= ~2e-9 (v1: 25)
NH_CHECK_N = (1, 4, 16, 64)
VP_CHECK_N = (1, 4, 16)
Z0_BOUNDARY = None  # filled in main(): rim angle where LWZ's Z0 changes sign


def z0_boundary(a=cf.A_LZ):
    """Rim angle phi* with Z0 < 0 exactly for phi > phi* (2 a sin(phi + pi/6) = 1)."""
    return math.pi - math.asin(1.0 / (2.0 * a)) - math.pi / 6


# ---------------------------------------------------------------------------
# parametrisation
# ---------------------------------------------------------------------------
def unpack(x, n, lo=cf.T_LO, hi=cf.T_HI):
    y, z = x[:n + 2], x[n + 2:]
    e = np.exp(y - y.max())
    cum = np.cumsum(e) / e.sum()
    t = lo + (hi - lo) * cum[:n + 1]
    frac = 1.0 / (1.0 + np.exp(-z))
    cfrac = 1.0 / (1.0 + np.exp(z))
    return t, frac, cfrac


def pack(t, frac, lo=cf.T_LO, hi=cf.T_HI):
    gaps = np.diff(np.r_[lo, np.asarray(t, dtype=float), hi])
    gaps = np.maximum(gaps, 1e-10)
    y = np.clip(np.log(gaps) - np.log(gaps).mean(), -Y_BOUND, Y_BOUND)
    f = np.clip(np.asarray(frac, dtype=float), 1e-9, 1 - 1e-9)
    z = np.clip(np.log(f / (1 - f)), -Z_BOUND, Z_BOUND)
    return np.r_[y, z]


def objective(x, n):
    t, frac, cfrac = unpack(x, n)
    v = cf.delta_vec(t, frac, cfrac=cfrac)
    return v if np.isfinite(v) else 1.0


def gradient(x, n, h=1e-6):
    g = np.empty_like(x)
    for k in range(len(x)):
        xp = x.copy(); xp[k] += h
        xm = x.copy(); xm[k] -= h
        g[k] = (objective(xp, n) - objective(xm, n)) / (2 * h)
    return g


def optimise(x0, n, time_limit):
    t0 = time.time()
    best = {"f": objective(x0, n), "x": x0.copy()}

    class _Stop(Exception):
        pass

    def fun(x):
        f = objective(x, n)
        if f < best["f"]:
            best["f"], best["x"] = f, x.copy()
        if time.time() - t0 > time_limit:
            raise _Stop()
        return f, gradient(x, n)

    bounds = [(-Y_BOUND, Y_BOUND)] * (n + 2) + [(-Z_BOUND, Z_BOUND)] * n
    nit = None
    try:
        res = minimize(fun, x0, jac=True, method="L-BFGS-B", bounds=bounds,
                       options={"maxiter": 20000, "maxfun": 40000, "ftol": 1e-20, "gtol": 1e-14,
                                "maxcor": 30})
        nit = int(res.nit)
    except _Stop:
        pass
    return best["x"], best["f"], nit, round(time.time() - t0, 1)


def starts(n, prev):
    phi = Z0_BOUNDARY
    out = []
    for lo, hi, z in ((phi, cf.T_HI - 1e-3, 0.0), (phi, cf.T_HI - 1e-3, 3.0),
                      (max(cf.T_LO + 1e-3, phi - 0.05), cf.T_HI - 1e-2, 0.0)):
        t = np.linspace(lo, hi, n + 1)
        out.append((f"uniform[{lo:.3f},{hi:.3f}] z={z}", pack(t, np.full(n, 1 / (1 + math.exp(-z))))))
    if prev is not None:
        tp, fp = prev
        npv = len(fp)
        k = np.linspace(0, npv, n + 1)
        t = np.interp(k, np.arange(npv + 1), tp)
        mid = (np.arange(n) + 0.5) * npv / n - 0.5
        f = np.interp(mid, np.arange(npv), fp)
        out.append(("interpolated from previous n", pack(t, f)))
    return out


def mp_dj(t, s):
    return float(cf.mp_value(t, s))


# ---------------------------------------------------------------------------
# independent cross-checks on the pure cone body conv(disk U P0)
# ---------------------------------------------------------------------------
def newton_hull_check(t, s, a=cf.A_LZ):
    """newton_hull.py with D_1 symmetry: the chain and its mirror image, so the change is 2 dJ."""
    import newton_hull as nh
    pts = cf.chain_points(t, s, a)
    prob = nh.Problem(k=1, delta=0.0, H=1.0)
    base = np.array([[a, 0.0, 1.0]])
    params = np.array([[a, 0.0, 1.0]] + [[math.hypot(x, y), math.atan2(y, x), h] for x, y, h in pts])
    v0 = prob.value(base)
    v1 = prob.value(params)
    dj = mp_dj(t, s)
    return {"nh_base": v0, "base_minus_exact": v0 - math.pi * (1 + 1.5 * a * a),
            "nh_change": v1 - v0, "closed_form_change": 2 * dj,
            "nh_minus_closed_form": (v1 - v0) - 2 * dj}


def verify_poly_check(t, s, a=cf.A_LZ):
    import verify_poly as vp
    pts = cf.chain_points(t, s, a)
    c0 = vp.check(np.array([[a, 0.0, 1.0]]), 0.0)
    c1 = vp.check(np.array([[a, 0.0, 1.0]] + [list(p) for p in pts]), 0.0)
    dj = mp_dj(t, s)
    return {"vp_base": c0["value"], "vp_base_minus_exact": c0["value"] - math.pi * (1 + 1.5 * a * a),
            "vp_change": c1["value"] - c0["value"], "closed_form_change": dj,
            "vp_minus_closed_form": (c1["value"] - c0["value"]) - dj,
            "plain_change": c1["plain_richardson"][-1] - c0["plain_richardson"][-1]}


# ---------------------------------------------------------------------------
def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_conefix"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest.txt"), "w") as fh:
        fh.write(buf.getvalue())
    info = {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok": res.wasSuccessful()}
    print(buf.getvalue(), flush=True)
    return info


def dump(path, obj):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1)
    os.replace(path + ".tmp", path)


def main():
    global Z0_BOUNDARY
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--seconds-per-start", type=float, default=90.0)
    ap.add_argument("--n-max", type=int, default=max(N_LIST))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    Z0_BOUNDARY = z0_boundary()
    T0 = time.time()
    out = {"study": "newton-tall-bodies arm 3 (conefix), pre-registered in PREREG-CONEFIX.md, "
                    "amended in AMENDMENT-CONEFIX-1.md (job newton-conefix-v2)",
           "reference": {"J_LZ": cf.J_LZ, "a": cf.A_LZ, "conical_arc": [cf.ALPHA_LZ, cf.T_HI],
                         "chain_range": [cf.T_LO, cf.T_HI], "z0_sign_change_angle": Z0_BOUNDARY},
           "unittest": None, "chains": [], "cross_checks": {}, "grading": {}}
    try:
        out["unittest"] = run_tests(args.out_dir)
    except Exception as exc:  # pragma: no cover
        out["unittest"] = {"ok": False, "error": repr(exc)}
    dump(os.path.join(args.out_dir, "conefix_results.json"), out)

    prev = None
    best_overall = None
    for n in [m for m in N_LIST if m <= args.n_max]:
        rec = {"n": n, "starts": []}
        try:
            best = None
            for label, x0 in starts(n, prev):
                x, f, nit, secs = optimise(x0, n, args.seconds_per_start)
                t_, fr_, _ = unpack(x, n)
                djm = mp_dj(t_, cf.abs_s(t_, fr_))
                rec["starts"].append({"start": label, "dJ_float": f, "dJ_mp50": djm,
                                      "iterations": nit, "seconds": secs})
                if best is None or djm < best[1]:
                    best = (x, djm, label, f)
            t, frac, cfrac = unpack(best[0], n)
            s = cf.abs_s(t, frac)
            val = cf.validity_float(t, s)
            dj = best[1]
            closed_float = float(cf.chain_generic(t, s)["dJ"])
            rec.update({
                "dJ": dj, "dJ_mp50": cf.mp_value(t, s), "four_dJ": 4 * dj,
                "J_new": cf.J_LZ + 4 * dj, "best_start": best[2], "validity": val,
                "stable_float_minus_mp": best[3] - dj,
                "closed_form_float_minus_mp": closed_float - dj,
                "t": [float(x) for x in t], "frac": [float(x) for x in frac],
                "one_minus_frac": [float(x) for x in cfrac], "s": [float(x) for x in s],
                "h": [float(p[2]) for p in cf.chain_points(t, s)],
                "t_first": float(t[0]), "t_last": float(t[-1]), "max_frac": float(np.max(frac)),
                "points": cf.chain_points(t, s),
            })
            prev = (np.asarray(t), np.asarray(frac))
            if val["ok"]:
                try:
                    rec["interval"] = cf.interval_enclosure(rec["t"], rec["s"])
                except Exception as exc:
                    rec["interval"] = {"error": f"{type(exc).__name__}: {exc}",
                                       "traceback": traceback.format_exc()}
            if val["ok"] and (best_overall is None or dj < best_overall["dJ"]):
                best_overall = rec
        except Exception as exc:
            rec["error"] = f"{type(exc).__name__}: {exc}"
            rec["traceback"] = traceback.format_exc()
        out["chains"].append(rec)
        print(f"n={n:4d} dJ={rec.get('dJ')} 4dJ={rec.get('four_dJ')} ok={rec.get('validity', {}).get('ok')} "
              f"upper={rec.get('interval', {}).get('dJ_upper')}", flush=True)
        dump(os.path.join(args.out_dir, "conefix_results.json"), out)

    # cross-checks
    for rec in out["chains"]:
        if "t" not in rec:
            continue
        if rec["n"] in NH_CHECK_N or rec is best_overall:
            try:
                out["cross_checks"][f"newton_hull_n{rec['n']}"] = newton_hull_check(rec["t"], rec["s"])
            except Exception as exc:
                out["cross_checks"][f"newton_hull_n{rec['n']}"] = {"error": f"{type(exc).__name__}: {exc}"}
        if rec["n"] in VP_CHECK_N:
            try:
                out["cross_checks"][f"verify_poly_n{rec['n']}"] = verify_poly_check(rec["t"], rec["s"])
            except Exception as exc:
                out["cross_checks"][f"verify_poly_n{rec['n']}"] = {"error": f"{type(exc).__name__}: {exc}"}
        dump(os.path.join(args.out_dir, "conefix_results.json"), out)

    # body file: all 4n points of the best chain, LWZ convention too
    if best_overall is not None:
        pts = cf.all_symmetric_copies(best_overall["points"])
        body = {"description": "Improved body = conv(Lokutsievskiy-Zelikin body U these points). "
                               "Concave convention: (x, y, height), base disk at height 0, LZ ridge at "
                               "height 1. LWZ convex convention: (x, y, -height). Exact chain inputs: "
                               "t and s (binary floats) on the cone with apex (a, 0, 1).",
                "n_per_conical_part": best_overall["n"], "t": best_overall["t"], "s": best_overall["s"],
                "a": cf.A_LZ, "points_concave": pts,
                "points_lwz_convex": [(x, y, -h) for x, y, h in pts],
                "J_inf_new": best_overall["J_new"], "J_LZ": cf.J_LZ, "four_dJ": best_overall["four_dJ"],
                "interval": best_overall.get("interval")}
        dump(os.path.join(args.out_dir, "best_body.json"), body)

    # grading (PREREG-CONEFIX.md + AMENDMENT-CONEFIX-1.md)
    g = out["grading"]
    g["C0_tests"] = {"verdict": "pass" if (out["unittest"] or {}).get("ok") else "fail", "detail": out["unittest"]}
    if best_overall is not None:
        iv = best_overall.get("interval", {})
        ok = bool(iv.get("dJ_upper_is_negative")) and bool(iv.get("checks", {}).get("ok"))
        g["C1_rigorous_improvement"] = {"n": best_overall["n"], "dJ": best_overall["dJ"],
                                        "dJ_upper": iv.get("dJ_upper"), "checks": iv.get("checks"),
                                        "J_new": best_overall["J_new"],
                                        "verdict": "pass" if ok else "fail"}
        g["C2_size_at_least_1e-6"] = {"four_dJ": best_overall["four_dJ"],
                                       "four_dJ_upper": iv.get("four_dJ_upper"),
                                       "verdict": "pass" if (ok and best_overall["four_dJ"] <= -1e-6
                                                             and float(iv.get("four_dJ_upper")) <= -1e-6)
                                       else "fail"}
        nh = [v for k, v in out["cross_checks"].items() if k.startswith("newton_hull") and "error" not in v]
        vp = [v for k, v in out["cross_checks"].items() if k.startswith("verify_poly") and "error" not in v]
        nh_ok = bool(nh) and all(abs(v["nh_minus_closed_form"]) <= 1e-11 for v in nh)
        vp_ok = bool(vp) and all(abs(v["vp_minus_closed_form"]) <= 1e-8 + 1e-3 * abs(v["closed_form_change"]) for v in vp)
        g["C3_independent_checks"] = {
            "newton_hull_max_abs_diff": max((abs(v["nh_minus_closed_form"]) for v in nh), default=None),
            "verify_poly_max_abs_diff": max((abs(v["vp_minus_closed_form"]) for v in vp), default=None),
            "n_newton_hull": len(nh), "n_verify_poly": len(vp),
            "errors": {k: v["error"] for k, v in out["cross_checks"].items() if "error" in v},
            "verdict": "pass" if (nh_ok and vp_ok) else "fail"}
        series = [(c["n"], c["dJ"]) for c in out["chains"] if "dJ" in c]
        rig = [(c["n"], c.get("interval", {}).get("dJ_upper")) for c in out["chains"] if "dJ" in c]
        mono = all(series[i + 1][1] <= series[i][1] + 1e-12 for i in range(len(series) - 1))
        extrap = None
        if len(series) >= 3:
            (n1, v1), (n2, v2), (n3, v3) = series[-3:]
            if (v1 - v2) * (v2 - v3) > 0 and abs(v2 - v3) < abs(v1 - v2):
                extrap = v3 - (v2 - v3) ** 2 / ((v1 - v2) - (v2 - v3))
        g["C4_exploratory_n_dependence"] = {"series": series, "rigorous_upper_series": rig,
                                            "monotone": mono, "aitken_limit_dJ": extrap,
                                            "best_t_first": best_overall["t_first"],
                                            "best_t_last": best_overall["t_last"],
                                            "z0_sign_change_angle": Z0_BOUNDARY,
                                            "best_max_frac": best_overall["max_frac"],
                                            "best_min_h": min(best_overall["h"])}
    else:
        g["C1_rigorous_improvement"] = {"verdict": "fail", "reason": "no valid chain"}
    out["elapsed_s"] = round(time.time() - T0, 1)
    dump(os.path.join(args.out_dir, "conefix_results.json"), out)
    print(json.dumps(g, indent=1, default=str))


if __name__ == "__main__":
    main()
