# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Second pre-registered arm of newton-tall-bodies: start from the Lokutsievskiy-Zelikin body.

See PREREG-LZ.md. Two stages, both for the infinite-height functional
J_inf(u) = int_{unit disk} |grad u|^-2 (delta = 0, 0 <= u <= 1):

  Stage 1 (validation, class E_1). Bodies conv(disk U points on the symmetry axis
  y = 0), i.e. a polygonal profile curve in the plane y = 0 with D_2 symmetry. This is
  exactly the class E_1 in which Lokutsievskiy & Zelikin (ESAIM COCV 2020) found their
  body, J_inf = 2.140225047120 (LWZ, Calc. Var. 2022). Every polygonal profile lies in
  E_1, so its value must stay >= that number, and must approach it as the profile is
  refined. Two independent chains (different starting curves) double the number of
  profile points from 24 to 384.

  Stage 2 (record attempt). Starting from the best stage-1 body, points off the axis
  are allowed (Wachsmuth-style refinement plus seeds placed just above the conical
  part, where LWZ 2022, Theorem 6, prove that a local improvement exists). Profile
  points stay on the axis; every other coordinate is free.

Every body is conv(disk U finitely many points), so every value is a true upper bound
for the infimum of J_inf. Final bodies are re-checked by verify_poly.py, which shares no
code with newton_hull.py.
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

import numpy as np

import newton_hull as nh
import verify_poly as vp

LZ_JINF = 2.140225047120         # LWZ 2022, Sec. 6: Lokutsievskiy-Zelikin body in E_1
LZ_RIDGE = 0.5300674211893       # v'(+0): half-length of its front ridge
LZ_EPS = 0.296085                # angular width of its conical part
SCREWDRIVER_A = (3 * math.pi - math.sqrt(9 * math.pi ** 2 - 64)) / 8
SCREWDRIVER_JINF = math.pi - 4 * SCREWDRIVER_A + 1.5 * math.pi * SCREWDRIVER_A ** 2 - 4 / 3 * SCREWDRIVER_A ** 3

CHAINS = [  # name, ridge start a, profile exponent p
    ("e1-chain-A", 0.53, 1.6),
    ("e1-chain-B", 0.56, 1.25),
]
CHAIN_N = [24, 48, 96, 192, 384]          # nominal points on the half profile
CHAIN_MINUTES = [6, 8, 14, 24, 40]
STAGE2 = [  # name, seed, lift of the conical-part seeds, minutes
    ("lz-free-s0", 0, 2e-4, 190),
    ("lz-free-s1", 1, 1e-3, 190),
]
LEVELS2 = [  # (eps for new points, max new points, maxiter)
    (1e-3, 80, 1500),
    (3e-4, 150, 2000),
    (1e-4, 250, 2500),
    (3e-5, 300, 3000),
]


class LZProblem(nh.Problem):
    """newton_hull.Problem in which points with phi == 0 stay on the symmetry axis."""

    def __init__(self, k: int, delta: float, H: float):
        super().__init__(k, delta, H)
        self.fixed_axis = np.zeros(0, dtype=bool)

    def bounds(self, n: int, rmax: float = 0.9995, zmin_frac: float = 1e-6):
        b = super().bounds(n, rmax, zmin_frac)
        for i in range(min(n, len(self.fixed_axis))):
            if self.fixed_axis[i]:
                b[3 * i + 1] = (0.0, 0.0)
        return b

    def optimise(self, params, **kw):
        params = np.asarray(params, dtype=float).reshape(-1, 3)
        self.fixed_axis = params[:, 1] == 0.0
        return super().optimise(params, **kw)


def axis_init(n: int, a: float = 0.53, p: float = 1.6, xmax: float = 0.995) -> np.ndarray:
    """Ridge end (a, 0, 1) plus n - 1 profile points on the concave curve z = 1 - t^p."""
    t = np.arange(1, n) / n
    x = a + (xmax - a) * t
    z = 1.0 - t ** p
    pts = [(a, 0.0, 1.0)] + [(float(xi), 0.0, float(zi)) for xi, zi in zip(x, z)]
    return np.array(pts, dtype=float)


def axis_double(params: np.ndarray) -> np.ndarray:
    """Insert a point between neighbouring profile points (lifted by the local curvature)
    and one point between the last profile point and the rim."""
    p = np.asarray(params, dtype=float)
    p = p[np.argsort(p[:, 0])]
    x, z = p[:, 0], p[:, 2]
    n = len(p)
    new = []
    for i in range(n - 1):
        h = x[i + 1] - x[i]
        if h < 1e-7:
            continue
        s = (z[i + 1] - z[i]) / h
        sl = (z[i] - z[i - 1]) / (x[i] - x[i - 1]) if i > 0 and x[i] - x[i - 1] > 1e-12 else s
        sr = (z[i + 2] - z[i + 1]) / (x[i + 2] - x[i + 1]) if i + 2 < n and x[i + 2] - x[i + 1] > 1e-12 else s
        lo = 0.5 * (x[i] + x[i - 1]) if i > 0 else x[i]
        hi = 0.5 * (x[i + 2] + x[i + 1]) if i + 2 < n else x[i + 1]
        curv = max(0.0, sl - sr) / max(hi - lo, h)          # estimate of -u''
        zm = 0.5 * (z[i] + z[i + 1]) + max(0.125 * curv * h * h, 1e-10)
        new.append((0.5 * (x[i] + x[i + 1]), 0.0, min(zm, 1.0)))
    xl, zl = x[-1], z[-1]
    xn = min(0.5 * (xl + 1.0), 0.999)
    if xn > xl + 1e-7:
        new.append((xn, 0.0, zl * (1.0 - xn) / (1.0 - xl) * (1.0 + 1e-3)))
    if new:
        p = np.vstack([p, np.array(new, dtype=float)])
    return p[np.argsort(p[:, 0])]


def lz_seeds(prob: nh.Problem, params: np.ndarray, lift: float) -> np.ndarray:
    """Points just above the conical part of the current body (apex = ridge end), on rays
    towards rim angles near pi/2, where the LWZ non-optimality condition Z0 < 0 holds."""
    ridge = params[params[:, 2] >= 1.0 - 1e-12]
    a = float(ridge[:, 0].max()) if len(ridge) else LZ_RIDGE
    A = np.array([a, 0.0])
    pts = []
    for th in (1.40, 1.47, 1.52, 1.56):
        b = np.array([math.cos(th), math.sin(th)])
        for t in (0.3, 0.55, 0.8):
            pts.append(A + t * (b - A))
    xy = np.array(pts)
    z = prob.height(params, xy) + lift
    keep = z < 1.0 - 1e-6
    sec = np.array([prob.sym.to_sector(x, y) for x, y in xy])
    return np.vstack([params, np.c_[sec[keep], z[keep]]])


def verify(prob: nh.Problem, params: np.ndarray, delta: float) -> dict:
    import torch
    params = np.asarray(params, dtype=float)
    P, pid, ss, mm = prob.sym.images(params)
    try:
        st = nh.build_structure(P, ns=16384, grid=1 << 16, max_panel=math.pi / 96, all_candidates=True)
    except nh.StructureError:
        st = nh.robust_structure(P)
    fine = float(nh.value_torch(torch.tensor(params), prob.sym, pid, ss, mm, st, delta).item())
    t0 = time.time()
    chk = vp.check(P, delta)
    return {"value_fine_quadrature": fine, "area_error": st.area_error, "pieces": st.info,
            "independent_check": chk, "check_minus_exact_rot": chk["value"] - fine,
            "check_minus_exact_plain": chk["plain_richardson"][-1] - fine,
            "check_seconds": round(time.time() - t0, 1),
            "n_points_all_images": int(len(P)), "max_height": float(P[:, 2].max()),
            "max_radius": float(np.hypot(P[:, 0], P[:, 1]).max())}


def _dump(path, rec):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, path)


def run_chain(spec, out_dir, scale):
    import torch
    torch.set_num_threads(1)
    name, a0, p0 = spec
    path = os.path.join(out_dir, "chains", f"{name}.json")
    rec = {"name": name, "init_ridge": a0, "init_exponent": p0, "levels": []}
    prob = LZProblem(k=2, delta=0.0, H=1.0)
    t_start = time.time()
    try:
        params = axis_init(CHAIN_N[0], a=a0, p=p0)
        rec["initial_value"] = prob.value(params)
        for lvl, minutes in enumerate(CHAIN_MINUTES):
            t0 = time.time()
            if lvl > 0:
                params = axis_double(params)
            v_start = prob.value(params)
            params, _ = prob.optimise(params, maxiter=20000, time_limit=minutes * 60.0 * scale)
            params = prob.active(params)
            v = prob.value(params)
            ridge = params[params[:, 2] >= 1.0 - 1e-12]
            rec["levels"].append({
                "level": lvl, "nominal_points": CHAIN_N[lvl], "n_points": int(len(params)),
                "value_start": v_start, "value": v, "minus_lz": v - LZ_JINF,
                "all_on_axis": bool(np.all(params[:, 1] == 0.0)),
                "ridge_half_length": float(ridge[:, 0].max()) if len(ridge) else None,
                "seconds": round(time.time() - t0, 1), "evals": prob.n_eval, "failed_evals": prob.n_fail,
                "params": params.tolist()})
            _dump(path, rec)
        rec["verification"] = verify(prob, params, 0.0)
        rec["status"] = "ok"
    except Exception as exc:
        rec["status"] = "error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
    rec["elapsed_s"] = round(time.time() - t_start, 1)
    _dump(path, rec)
    return rec


def run_stage2(spec, start_params, out_dir, scale):
    import torch
    torch.set_num_threads(1)
    name, seed, lift, minutes = spec
    rng = np.random.default_rng(seed)
    path = os.path.join(out_dir, "runs", f"{name}.json")
    rec = {"name": name, "seed": seed, "seed_lift": lift, "budget_minutes": minutes * scale, "history": []}
    prob = LZProblem(k=2, delta=0.0, H=1.0)
    t0 = time.time()
    budget = minutes * 60.0 * scale
    best = (math.inf, None)
    try:
        params = np.asarray(start_params, dtype=float)
        rec["start_value"] = prob.value(params)
        params = lz_seeds(prob, params, lift)
        rec["seeded_value"] = prob.value(params)
        plan = LEVELS2 + [(None, 0, 4000)]
        for lvl, (eps, max_new, maxiter) in enumerate(plan):
            left = budget - (time.time() - t0)
            if left < 30:
                break
            share = left / max(1, len(plan) - lvl)
            params, _ = prob.optimise(params, maxiter=maxiter, time_limit=share)
            params = prob.active(params)
            v = prob.value(params)
            if v < best[0]:
                best = (v, params.copy())
            rec["history"].append({"level": lvl, "value": v, "minus_lz": v - LZ_JINF,
                                   "n_params": int(len(params)),
                                   "n_off_axis": int(np.sum(params[:, 1] != 0.0)),
                                   "elapsed_s": round(time.time() - t0, 1), "evals": prob.n_eval,
                                   "failed_evals": prob.n_fail})
            rec["best_value"] = best[0]
            rec["best_params"] = best[1].tolist()
            _dump(path, rec)
            if eps is not None and time.time() - t0 < budget - 60:
                params = prob.refine(params, eps=eps, max_new=max_new, rng=rng)
        rec["verification"] = verify(prob, best[1], 0.0)
        rec["status"] = "ok"
    except Exception as exc:
        rec["status"] = "error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
    rec["elapsed_s"] = round(time.time() - t0, 1)
    _dump(path, rec)
    return rec


def grade(chains, recs):
    """Apply the pre-registered criteria of PREREG-LZ.md."""
    g = {}
    ok_chains = [c for c in chains if c.get("levels")]
    if ok_chains:
        allv = [lv["value"] for c in ok_chains for lv in c["levels"]]
        g["P0a_e1_never_below_lz"] = {
            "min_value": min(allv), "min_minus_lz": min(allv) - LZ_JINF,
            "verdict": "pass" if min(allv) >= LZ_JINF - 1e-9 else "fail (bug, or LZ is not the E_1 minimum)"}
        last = [c["levels"][-1] for c in ok_chains]
        bl = min(lv["value"] for lv in last)
        g["P0b_e1_converges_to_lz"] = {
            "best_final_value": bl, "minus_lz": bl - LZ_JINF,
            "final_n_points": [lv["n_points"] for lv in last],
            "verdict": "pass" if LZ_JINF - 1e-9 <= bl <= LZ_JINF + 1e-5 else "fail"}
        orders = {}
        for c in ok_chains:
            v = [lv["value"] for lv in c["levels"]]
            if len(v) >= 3 and v[-3] - v[-2] > 0 and v[-2] - v[-1] > 0:
                q = (v[-3] - v[-2]) / (v[-2] - v[-1])
                order = math.log2(q)
                extrap = v[-1] - (v[-2] - v[-1]) / (q - 1.0) if q > 1.0 else None
                orders[c["name"]] = {"observed_order": order, "aitken_extrapolation": extrap,
                                     "extrapolation_minus_lz": (extrap - LZ_JINF) if extrap is not None else None}
        g["P0c_convergence_exploratory"] = orders
        g["P0d_ridge_half_length_exploratory"] = {
            c["name"]: {"value": c["levels"][-1]["ridge_half_length"], "lz": LZ_RIDGE} for c in ok_chains}
        vers = [c["verification"] for c in ok_chains if c.get("verification")]
        if vers:
            worst = max(abs(v["check_minus_exact_rot"]) for v in vers)
            g["P3L_independent_check_on_e1_bodies"] = {
                "max_abs_check_minus_exact_rot": worst,
                "max_abs_check_minus_exact_plain": max(abs(v["check_minus_exact_plain"]) for v in vers),
                "verdict": "pass" if worst <= 1e-7 else "fail"}
    ok = [r for r in recs if r.get("status") == "ok"]
    if ok:
        best = min(ok, key=lambda r: r["verification"]["value_fine_quadrature"])
        v = best["verification"]
        val = v["value_fine_quadrature"]
        agree = abs(v["check_minus_exact_rot"]) <= 1e-7
        g["P1L_record_below_lz"] = {
            "best_run": best["name"], "value": val, "lz_value": LZ_JINF, "gain": LZ_JINF - val,
            "independent_check_value": v["independent_check"]["value"],
            "independent_check_agrees_1e-7": agree,
            "verdict": "pass" if (val <= LZ_JINF - 1e-6 and agree) else "fail"}
        start = best.get("start_value")
        if start is not None:
            g["P2L_beats_own_e1_start"] = {"start": start, "value": val, "gain": start - val,
                                           "verdict": "pass" if start - val > 1e-7 else "fail"}
        g["P4L_below_screwdriver"] = {"value": val, "screwdriver": SCREWDRIVER_JINF,
                                      "verdict": "pass" if val < SCREWDRIVER_JINF else "fail"}
    return g


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_lz", "test_newton_hull"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest.txt"), "w") as fh:
        fh.write(buf.getvalue())
    info = {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok": res.wasSuccessful()}
    _dump(os.path.join(out_dir, "unittest.json"), info)
    print(buf.getvalue(), flush=True)
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--minutes-scale", type=float, default=1.0)
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    t0 = time.time()
    tests = None if args.skip_tests else run_tests(args.out_dir)
    ctx = mp.get_context("spawn")
    with ctx.Pool(2) as pool:
        chains = pool.starmap(run_chain, [(c, args.out_dir, args.minutes_scale) for c in CHAINS])
    finished = [c for c in chains if c.get("levels")]
    recs = []
    if finished:
        start_chain = min(finished, key=lambda c: c["levels"][-1]["value"])
        start = start_chain["levels"][-1]["params"]
        with ctx.Pool(2) as pool:
            recs = pool.starmap(run_stage2, [(s, start, args.out_dir, args.minutes_scale) for s in STAGE2])
    summary = {
        "study": "newton-tall-bodies, arm LZ (pre-registered, see PREREG-LZ.md)",
        "reference": {"lz_jinf": LZ_JINF, "lz_ridge_half_length": LZ_RIDGE, "lz_conical_width": LZ_EPS,
                      "screwdriver_jinf": SCREWDRIVER_JINF},
        "unittest": tests,
        "chains": [{"name": c.get("name"), "status": c.get("status"), "error": c.get("error"),
                    "values": [lv["value"] for lv in c.get("levels", [])],
                    "n_points": [lv["n_points"] for lv in c.get("levels", [])]} for c in chains],
        "stage2": [{"name": r.get("name"), "status": r.get("status"), "error": r.get("error"),
                    "start_value": r.get("start_value"), "best_value": r.get("best_value"),
                    "fine": r.get("verification", {}).get("value_fine_quadrature"),
                    "check_minus_exact_rot": r.get("verification", {}).get("check_minus_exact_rot"),
                    "n_params": len(r.get("best_params") or [])} for r in recs],
        "grading": grade(chains, recs),
        "elapsed_s": round(time.time() - t0, 1),
    }
    _dump(os.path.join(args.out_dir, "summary.json"), summary)
    print(json.dumps(summary["grading"], indent=1))


if __name__ == "__main__":
    main()
