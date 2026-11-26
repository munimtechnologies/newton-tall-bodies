# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Pre-registered runs of the newton-tall-bodies study (see PREREG.md).

Each run optimises a convex body conv(disk x {0} U points) under D_k symmetry,
refining Wachsmuth-style (points added just above the boundary), and writes its
best body, the exact value, and an independent polyhedral check to /out.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import time
import traceback

import numpy as np

# published reference values (see PREREG.md for sources)
LZ_JINF = 2.140225047120          # Lokutsievskiy-Zelikin limit body, LWZ 2022 Sec. 6
SCREWDRIVER_A = (3 * math.pi - math.sqrt(9 * math.pi ** 2 - 64)) / 8
SCREWDRIVER_JINF = math.pi - 4 * SCREWDRIVER_A + 1.5 * math.pi * SCREWDRIVER_A ** 2 - 4 / 3 * SCREWDRIVER_A ** 3
W25 = {  # Wachsmuth, arXiv:2511.09177, Tables 1 (free) and 2 (restricted)
    1.0: {"k": 3, "free": 1.1377471863594, "restricted": 1.137729313},
    1.5: {"k": 2, "free": 0.6999056973373, "restricted": 0.699881606},
}

RUNS = [
    # name, delta, H, k, init, seed, minutes
    ("jinf-k2-s0", 0.0, 1.0, 2, "screwdriver", 0, 70),
    ("jinf-k1-s0", 0.0, 1.0, 1, "screwdriver", 0, 70),
    ("m1.5-k2-s0", 1.0, 1.5, 2, "front", 0, 45),
    ("m1.0-k3-s0", 1.0, 1.0, 3, "front", 0, 45),
    ("jinf-k2-s1", 0.0, 1.0, 2, "screwdriver", 1, 60),
    ("m2.0-k2-s0", 1.0, 2.0, 2, "front", 0, 40),
    ("m3.0-k2-s0", 1.0, 3.0, 2, "front", 0, 40),
    ("m5.0-k2-s0", 1.0, 5.0, 2, "front", 0, 40),
    ("jinf-k3-s0", 0.0, 1.0, 3, "tip", 0, 40),
    ("jinf-k2-s2", 0.0, 1.0, 2, "screwdriver", 2, 60),
]

LEVELS = [  # (eps for the new points, max new points, maxiter)
    (3e-3, 60, 1500),
    (1e-3, 150, 2000),
    (3e-4, 300, 2500),
    (1e-4, 500, 3000),
    (3e-5, 700, 3000),
]


def initial(prob, init: str, rng):
    import newton_hull as nh
    H, k = prob.H, prob.sym.k
    if init == "screwdriver":
        a = SCREWDRIVER_A
        base = [(a, 0.0, H)] if k == 2 else [(a, 0.0, H), (a, math.pi, H)]
    elif init == "tip":
        base = [(0.0, 0.0, H)]
    elif init == "front":
        # small flat front (radius 0.3) given by points at height H
        m = 4
        base = [(0.3, prob.sym.sector * j / (m - 1), H) for j in range(m)]
    else:
        raise ValueError(init)
    params = np.array(base, dtype=float)
    # random extra points lifted just above the current body
    n = 25
    r = np.sqrt(rng.uniform(0.0, 0.95 ** 2, n))
    ph = rng.uniform(0.0, prob.sym.sector, n)
    xy = np.c_[r * np.cos(ph), r * np.sin(ph)]
    z = prob.height(params, xy) + 3e-3 * H
    keep = z < H * (1 - 0.03) if prob.delta == 0 else np.ones(n, dtype=bool)
    z = np.minimum(z, H)
    params = np.vstack([params, np.c_[r[keep], ph[keep], z[keep]]])
    return params


def run_one(spec, out_dir):
    import torch
    torch.set_num_threads(1)
    import newton_hull as nh
    name, delta, H, k, init, seed, minutes = spec
    rng = np.random.default_rng(seed)
    t0 = time.time()
    budget = minutes * 60.0
    prob = nh.Problem(k=k, delta=delta, H=H)
    rec = {"name": name, "delta": delta, "H": H, "k": k, "init": init, "seed": seed,
           "budget_minutes": minutes, "history": []}
    path = os.path.join(out_dir, "runs", f"{name}.json")
    best = (math.inf, None)
    try:
        params = initial(prob, init, rng)
        rec["initial_value"] = prob.value(params)
        for lvl, (eps, max_new, maxiter) in enumerate(LEVELS + [(None, 0, 4000)]):
            left = budget - (time.time() - t0)
            if left < 30:
                break
            share = left / max(1, (len(LEVELS) + 1 - lvl))
            params, v = prob.optimise(params, maxiter=maxiter, time_limit=share)
            params = prob.active(params)
            v = prob.value(params)
            if v < best[0]:
                best = (v, params.copy())
            rec["history"].append({"level": lvl, "value": v, "n_params": int(len(params)),
                                   "elapsed_s": round(time.time() - t0, 1), "evals": prob.n_eval,
                                   "failed_evals": prob.n_fail})
            rec["best_value"] = best[0]
            rec["best_params"] = best[1].tolist()
            _dump(path, rec)
            if eps is not None and time.time() - t0 < budget - 60:
                params = prob.refine(params, eps=eps, max_new=max_new, rng=rng)
        # final verification of the best body
        bv, bp = best
        P, pid, ss, mm = prob.sym.images(bp)
        try:
            st = nh.build_structure(P, ns=16384, grid=1 << 16, max_panel=math.pi / 96, all_candidates=True)
        except nh.StructureError:
            st = nh.robust_structure(P)
        import torch as _t
        fine = float(nh.value_torch(_t.tensor(bp), prob.sym, pid, ss, mm, st, delta).item())
        chk = nh.richardson_check(P, delta)
        rec["verification"] = {
            "value_default": bv,
            "value_fine_quadrature": fine,
            "area_error": st.area_error,
            "pieces": st.info,
            "polyhedral_check": chk,
            "check_minus_exact": chk["richardson"][-1] - fine,
            "points_all_images": P.tolist(),
            "max_height": float(P[:, 2].max()),
            "max_radius": float(np.hypot(P[:, 0], P[:, 1]).max()),
        }
        rec["status"] = "ok"
    except Exception as exc:  # keep whatever was found
        rec["status"] = "error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
    rec["elapsed_s"] = round(time.time() - t0, 1)
    _dump(path, rec)
    return rec


def _dump(path, rec):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, path)


def grade(recs):
    """Apply the pre-registered criteria of PREREG.md."""
    g = {}
    jinf = [r for r in recs if r.get("delta") == 0.0 and r.get("status") == "ok"]
    best_j = min(jinf, key=lambda r: r["verification"]["value_fine_quadrature"]) if jinf else None
    if best_j:
        v = best_j["verification"]
        val = v["value_fine_quadrature"]
        agree = abs(v["check_minus_exact"]) <= 1e-7
        g["P1_record_jinf"] = {
            "best_run": best_j["name"], "value": val, "lz_value": LZ_JINF, "gain": LZ_JINF - val,
            "independent_check_agrees_1e-7": agree,
            "verdict": "pass" if (val <= LZ_JINF - 1e-6 and agree) else "fail"}
        g["P2_below_screwdriver"] = {"value": val, "screwdriver": SCREWDRIVER_JINF,
                                     "verdict": "pass" if val < SCREWDRIVER_JINF else "fail"}
        k1 = [r for r in jinf if r["k"] == 1]
        k2 = [r for r in jinf if r["k"] == 2]
        if k1 and k2:
            b1 = min(r["verification"]["value_fine_quadrature"] for r in k1)
            b2 = min(r["verification"]["value_fine_quadrature"] for r in k2)
            g["P5_symmetry_k1_vs_k2"] = {"k1": b1, "k2": b2, "difference_k2_minus_k1": b2 - b1,
                                         "verdict": "k1 better by >1e-5" if b2 - b1 > 1e-5 else
                                         "no meaningful difference (<=1e-5)"}
    for M, ref in W25.items():
        rs = [r for r in recs if r.get("delta") == 1.0 and r.get("H") == M and r.get("status") == "ok"]
        if rs:
            val = min(r["verification"]["value_fine_quadrature"] for r in rs)
            g[f"P3_validation_M{M}"] = {
                "value": val, "wachsmuth_free": ref["free"], "wachsmuth_restricted": ref["restricted"],
                "diff_to_restricted": val - ref["restricted"],
                "verdict": "pass" if abs(val - ref["restricted"]) <= 1e-4 else "fail"}
    tall = {}
    for r in recs:
        if r.get("delta") == 1.0 and r.get("H", 0) >= 2.0 and r.get("status") == "ok":
            M = r["H"]
            val = r["verification"]["value_fine_quadrature"]
            tall[str(M)] = {"J": val, "M2J": M * M * val}
    if tall:
        seq = [tall[m]["M2J"] for m in sorted(tall, key=float)]
        jref = g.get("P1_record_jinf", {}).get("value")
        ok = all(seq[i] < seq[i + 1] for i in range(len(seq) - 1)) and (jref is None or seq[-1] < jref)
        g["P4_tall_bodies"] = {"values": tall, "verdict": "pass" if ok else "fail",
                               "rule": "M^2 J increasing in M and below the best J_inf found"}
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--only", default="")
    ap.add_argument("--minutes-scale", type=float, default=1.0)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    runs = [r for r in RUNS if not args.only or r[0] in args.only.split(",")]
    runs = [r[:6] + (r[6] * args.minutes_scale,) for r in runs]
    t0 = time.time()
    with mp.get_context("spawn").Pool(args.workers) as pool:
        recs = pool.starmap(run_one, [(r, args.out_dir) for r in runs])
    summary = {
        "study": "newton-tall-bodies v1 (pre-registered, see PREREG.md)",
        "reference": {"lz_jinf": LZ_JINF, "screwdriver_a": SCREWDRIVER_A, "screwdriver_jinf": SCREWDRIVER_JINF,
                      "wachsmuth_2025": {str(k): v for k, v in W25.items()}},
        "runs": [{k: r.get(k) for k in ("name", "delta", "H", "k", "init", "seed", "status", "best_value",
                                        "elapsed_s", "error")} |
                 {"fine": r.get("verification", {}).get("value_fine_quadrature"),
                  "check_minus_exact": r.get("verification", {}).get("check_minus_exact"),
                  "n_params": len(r.get("best_params") or [])} for r in recs],
        "grading": grade(recs),
        "elapsed_s": round(time.time() - t0, 1),
    }
    _dump(os.path.join(args.out_dir, "summary.json"), summary)
    print(json.dumps(summary["grading"], indent=1))


if __name__ == "__main__":
    main()
