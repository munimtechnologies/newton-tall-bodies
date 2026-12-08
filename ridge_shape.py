#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Arm 17a (PREREG-ARM17A.md, NOTE-ARM17-RIDGE.md): the ridge ceiling of Hoelder-only floors, and the pointwise
charge Phi_t of NOTE-ARM11-POINTWISE.md measured on real bodies.

Bodies are convex hulls of the unit disk at height 0 and points (x, y, z) with largest height 1; S_t = {u >= t}.
Level sets are built exactly from support functions as in gap_anatomy.py (arm 14): h_t(n) is the upper concave
envelope at height t of (0, 1) and (z_i, n . p_i); v(n) = -dh_t/dt is the normal speed of the level line.

Measured per level t (K equal-angle normals, edge lengths l_k, midpoint rule in t):
  F = sum v^3 l                       the body's own cost rate (J = int F dt)
  H = w^3 / P^2                       Hoelder charge (w = sum v l, P = sum l)
  L = 2 m V                           lemma term of NOTE-GAP-ANATOMY.md (m = w / P, V = sum (v - m)^2 l)
  g = (1 - h) / t                     pointwise floor of the speed: v >= g because h is concave in t and h_0 = 1
  SC = sum g^3 l                      shape charge: F >= SC (a functional of the level set alone, divided by t^3)
  W = min { sum v^3 l : v >= g, sum v l = w }   water-filling charge Phi_t of NOTE-ARM11-POINTWISE.md (Lemma 1):
                                      F >= W >= max(H, SC), with equality F = W = SC on every hull body
  C = w^3 / min(U(A), t w + 2A)^2     the coupled charge behind the published floors (U elementary or Bogosel)

Closed forms for the hull of the disk and the top segment [-a, a] x {0} x {1} (NOTE-ARM17-RIDGE.md, R2-R3):
  J(a) = pi - 4a + (3 pi / 2) a^2 - (4/3) a^3,  w = 2 (pi - 2a)(1 - t) + 4 a t,  P = 2 pi (1 - t) + 4 a t.

Usage: python ridge_shape.py OUT_DIR [quick]
"""
import json
import math
import os
import sys
import time

import numpy as np

import gap_anatomy as ga

PI = math.pi
A_STAR = (3.0 * PI - math.sqrt(9.0 * PI * PI - 64.0)) / 8.0      # best top-segment half-length, about 0.55527
HULL_AS = [0.0, 0.25, 0.5, A_STAR, 0.75, 0.9, 1.0]
GRIDS = [(2048, 1000), (4096, 2000)]                             # (K normals, Nt levels): coarse, fine
QUICK_GRIDS = [(512, 100), (1024, 200)]
SCAN_GRID = (1024, 400)
SCAN_A = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
SCAN_Z = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
FLOOR_BOG = 1.459
FLOOR_ELEM = 1.440
ARM14_H = 1.776648600                                            # GRADE-ARM14.md, fine grid
APEX_A = 0.4


# ---------------------------------------------------------------- closed forms for the top-segment hulls
def hull_points(a):
    if a <= 0.0:
        return np.array([[0.0, 0.0, 1.0]])
    return np.array([[a, 0.0, 1.0], [-a, 0.0, 1.0]])


def hull_J_exact(a):
    return PI - 4.0 * a + 1.5 * PI * a * a - (4.0 / 3.0) * a ** 3


def hull_w(a, t):
    return 2.0 * (PI - 2.0 * a) * (1.0 - t) + 4.0 * a * t


def hull_P(a, t):
    return 2.0 * PI * (1.0 - t) + 4.0 * a * t


def hull_H_quad(a, n=200000):
    """int_0^1 w^3 / P^2 dt for the top-segment hull, midpoint rule on the closed forms."""
    t = (np.arange(n) + 0.5) / n
    w, P = hull_w(a, t), hull_P(a, t)
    return float(np.sum(w ** 3 / P ** 2) / n)


def hull_lemma_quad(a, n=200000):
    """int_0^1 2 m V dt for the top-segment hull: sum v^2 l = (1 - t)(2 pi - 8a + pi a^2) + 4 a t."""
    t = (np.arange(n) + 0.5) / n
    w, P = hull_w(a, t), hull_P(a, t)
    S2 = (1.0 - t) * (2.0 * PI - 8.0 * a + PI * a * a) + 4.0 * a * t
    return float(np.sum(2.0 * (w / P) * (S2 - w * w / P)) / n)


# ---------------------------------------------------------------- level sets with every direction kept
def level_arrays(points, K, Nt):
    """Support values H, speeds V and edge lengths ell, each of shape (K, Nt), on midpoint levels t."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    pts = points[np.argsort(points[:, 2], kind="stable")]
    z = pts[:, 2]
    starts = np.array([0] + [i for i in range(1, len(z)) if z[i] - z[i - 1] > 1e-12], dtype=int)
    Zl = [0.0] + z[starts].tolist()
    Zarr = np.array(Zl)
    zmax = Zl[-1]
    t = zmax * (np.arange(Nt) + 0.5) / Nt
    th = 2.0 * PI * np.arange(K) / K
    N = np.vstack([np.cos(th), np.sin(th)])
    Sall = pts[:, :2] @ N                                                    # (npts, K)
    SgT = np.ascontiguousarray(np.maximum.reduceat(Sall, starts, axis=0).T)  # (K, groups)
    H = np.empty((K, Nt))
    V = np.empty((K, Nt))
    for j in range(K):
        s = [1.0]
        s.extend(SgT[j].tolist())
        hull = ga.upper_hull(Zl, s)
        hz = Zarr[hull]
        hs = np.array([s[i] for i in hull])
        seg = np.searchsorted(hz, t, side="right") - 1
        np.clip(seg, 0, len(hz) - 2, out=seg)
        slope = (hs[seg + 1] - hs[seg]) / (hz[seg + 1] - hz[seg])
        H[j] = hs[seg] + slope * (t - hz[seg])
        V[j] = -slope
    d = 2.0 * PI / K
    ell = (np.roll(H, 1, axis=0) + np.roll(H, -1, axis=0) - 2.0 * math.cos(d) * H) / math.sin(d)
    return {"t": t, "dt": zmax / Nt, "zmax": zmax, "H": H, "V": V, "ell": ell}


def waterfill(G, ell, w, iters=60):
    """Column by column: min of sum v^3 ell over v >= G with sum v ell = w. Returns (value, level lambda).

    The minimiser is v = max(G, lambda). lambda is bracketed from below, so the value is never above the minimum."""
    P = ell.sum(axis=0)
    lo = np.zeros(G.shape[1])
    hi = np.maximum(G.max(axis=0), w / np.maximum(P, 1e-300))
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        f = (np.maximum(G, mid[None, :]) * ell).sum(axis=0)
        up = f > w
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    val = (np.maximum(G, lo[None, :]) ** 3 * ell).sum(axis=0)
    return val, lo


def analyze(lv, with_bog=True, nbins=10):
    t, dt, H, V, ell = lv["t"], lv["dt"], lv["H"], lv["V"], lv["ell"]
    P = ell.sum(axis=0)
    A = 0.5 * (H * ell).sum(axis=0)
    w = (V * ell).sum(axis=0)
    S2 = (V * V * ell).sum(axis=0)
    F = (V ** 3 * ell).sum(axis=0)
    G = np.maximum((1.0 - H) / t[None, :], 0.0)
    SC = (G ** 3 * ell).sum(axis=0)
    diff = V - G
    min_v_minus_g = float(diff.min())
    nonhull = float(((diff > 1e-9) * ell).sum() / max(float(ell.sum()), 1e-300))
    del diff
    pos = P > 1e-12
    Ps = np.where(pos, P, 1.0)
    Hh = np.where(pos, w ** 3 / Ps ** 2, 0.0)
    m = np.where(pos, w / Ps, 0.0)
    Var = np.where(pos, S2 - w * w / Ps, 0.0)
    LEM = 2.0 * m * Var
    W, _lam = waterfill(G, ell, w)
    del G
    cpl = t * w + 2.0 * A
    Ue = ga.u_elem(A)
    Ub = np.minimum(np.array([ga.pmax_upper(float(a)) for a in A]), Ue) if with_bog else Ue

    def cost(U):
        den = np.minimum(U, cpl)
        okd = den > 1e-12
        return np.where(okd, w ** 3 / np.where(okd, den, 1.0) ** 2, 0.0)

    Cb, Ce = cost(Ub), cost(Ue)
    tot = lambda x: float(np.sum(x) * dt)
    J, Ht, SCt, Wt, Lt = tot(F), tot(Hh), tot(SC), tot(W), tot(LEM)
    loss = J - Ht
    scale = F + 1e-12
    res = {"J": J, "H": Ht, "SC": SCt, "W": Wt, "lemma_2mV": Lt, "H_plus_lemma": Ht + Lt,
           "C_bogosel": tot(Cb) if with_bog else None, "C_elementary": tot(Ce),
           "area_integral_w": tot(w), "hoelder_loss": loss,
           "capture_W": (Wt - Ht) / loss if loss > 1e-9 else None,
           "capture_SC": (SCt - Ht) / loss if loss > 1e-9 else None,
           "capture_lemma": Lt / loss if loss > 1e-9 else None,
           "min_v_minus_g": min_v_minus_g, "nonhull_boundary_fraction": nonhull,
           "max_W_minus_F_rel": float(np.max((W - F) / scale)),
           "min_W_minus_H_rel": float(np.min((W - Hh) / scale)),
           "min_W_minus_SC_rel": float(np.min((W - SC) / scale)),
           "max_P_over_cpl": float(np.max(np.where(cpl > 1e-12, P / np.where(cpl > 1e-12, cpl, 1.0), 0.0)))}
    n = len(t)
    per = max(1, n // nbins)
    bins = []
    for b in range(nbins):
        sl = slice(b * per, (b + 1) * per)
        bins.append({"t_lo": float(t[sl][0] - dt / 2), "t_hi": float(t[sl][-1] + dt / 2),
                     "J": float(np.sum(F[sl]) * dt), "H": float(np.sum(Hh[sl]) * dt),
                     "W": float(np.sum(W[sl]) * dt), "SC": float(np.sum(SC[sl]) * dt),
                     "lemma": float(np.sum(LEM[sl]) * dt)})
    return res, bins


def measure(points, K, Nt, with_bog=True):
    t0 = time.time()
    lv = level_arrays(points, K, Nt)
    if abs(lv["zmax"] - 1.0) > 1e-9:
        raise ValueError("ridge_shape needs a body of height 1, got %r" % (lv["zmax"],))
    res, bins = analyze(lv, with_bog=with_bog)
    res.update({"K": K, "Nt": Nt, "seconds": round(time.time() - t0, 1)})
    return res, bins


def scan_points(a, z1):
    """Top segment of half-length a at height 1 plus two rim points (+-1, 0) at height z1 (a two-level ridge)."""
    return np.array([[a, 0.0, 1.0], [-a, 0.0, 1.0], [1.0, 0.0, z1], [-1.0, 0.0, z1]])


# ---------------------------------------------------------------- main
def _fmt(x):
    return "None" if x is None else "%.6f" % x


def _line(tag, r):
    return ("RUN %s K=%d Nt=%d J=%.9f H=%.9f W=%.9f SC=%.9f lemma=%.9f C_bog=%s C_elem=%.9f capW=%s capSC=%s "
            "capLemma=%s nonhull=%.4f seconds=%s" % (
                tag, r["K"], r["Nt"], r["J"], r["H"], r["W"], r["SC"], r["lemma_2mV"],
                "None" if r["C_bogosel"] is None else "%.9f" % r["C_bogosel"], r["C_elementary"],
                _fmt(r["capture_W"]), _fmt(r["capture_SC"]), _fmt(r["capture_lemma"]),
                r["nonhull_boundary_fraction"], r["seconds"]))


def main(argv):
    if len(argv) < 2:
        print("usage: ridge_shape.py OUT_DIR [quick]")
        return 2
    out = argv[1]
    quick = len(argv) > 2 and argv[2] == "quick"
    os.makedirs(out, exist_ok=True)
    grids = QUICK_GRIDS if quick else GRIDS
    coarse, fine = grids[0], grids[-1]
    runs, bins_out = {}, {}

    def do(tag, pts, grid, with_bog=True):
        r, b = measure(pts, grid[0], grid[1], with_bog=with_bog)
        runs[tag] = r
        bins_out[tag] = b
        print(_line(tag, r))
        sys.stdout.flush()
        return r

    hull_tags = []
    for a in HULL_AS:
        tag = "hull_a%.5f" % a
        hull_tags.append((tag, a))
        r = do(tag, hull_points(a), fine)
        r["a"] = a
        r["J_exact"] = hull_J_exact(a)
        r["H_closed_form_quadrature"] = hull_H_quad(a)
        r["lemma_closed_form_quadrature"] = hull_lemma_quad(a)
    ridge_tag = hull_tags[-1][0]
    do("ridge_coarse", hull_points(1.0), coarse)
    do("apex_a%.2f" % APEX_A, ga.apex_points(APEX_A), fine, with_bog=False)
    pts, src = ga.load_record()
    print("BODY images=%d zmax=%.15g source_best_value=%.15f" % (len(pts), pts[:, 2].max(), src["best_value"]))
    rec = do("record", pts, fine)
    rec_c = do("record_coarse", pts, coarse)
    ridge, ridge_c = runs[ridge_tag], runs["ridge_coarse"]
    apex = runs["apex_a%.2f" % APEX_A]
    for b in bins_out["record"]:
        print("PATH record t=[%.1f,%.1f] J=%.6f H=%.6f W=%.6f SC=%.6f lemma=%.6f" % (
            b["t_lo"], b["t_hi"], b["J"], b["H"], b["W"], b["SC"], b["lemma"]))

    # exploratory scan: two-level ridges (not part of the outcome rule; gate T5 also covers them)
    scan = []
    sK, sN = (256, 100) if quick else SCAN_GRID
    for a in SCAN_A:
        for z1 in SCAN_Z:
            r, _ = ga.run_one(scan_points(a, z1), sK, sN, with_bog=False)
            scan.append({"a": a, "z1": z1, "J": r["J"], "H": r["H"], "lemma_2mV": r["lemma_2mV"],
                         "H_plus_lemma": r["H"] + r["lemma_2mV"], "C_elementary": r["C_elementary"]})
    best_H = min(scan, key=lambda s: s["H"])
    best_HL = min(scan, key=lambda s: s["H_plus_lemma"])
    print("RUN scan bodies=%d K=%d Nt=%d min_H=%.6f at a=%.1f z1=%.1f (J=%.6f) min_H_plus_lemma=%.6f at a=%.1f z1=%.1f "
          "min_C_elem=%.6f" % (len(scan), sK, sN, best_H["H"], best_H["a"], best_H["z1"], best_H["J"],
                               best_HL["H_plus_lemma"], best_HL["a"], best_HL["z1"],
                               min(s["C_elementary"] for s in scan)))

    tol = 5e-3 if quick else 2e-3
    main_tags = [tg for tg, _ in hull_tags] + ["record"]
    every = list(runs.values())
    gates = {}
    gates["T1a_hull_J_matches_closed_form"] = all(abs(runs[tg]["J"] - hull_J_exact(a)) <= tol for tg, a in hull_tags)
    gates["T1b_hull_H_matches_closed_form"] = all(
        abs(runs[tg]["H"] - runs[tg]["H_closed_form_quadrature"]) <= tol for tg, a in hull_tags)
    gates["T1c_area_integral_pi_1e-3"] = all(abs(r["area_integral_w"] - PI) <= (3e-3 if quick else 1e-3) for r in every)
    hullish = [runs[tg] for tg, _ in hull_tags] + [apex]
    gates["T2_shape_charge_exact_on_hulls_1e-8"] = all(
        abs(r["SC"] / r["J"] - 1.0) <= 1e-8 and abs(r["W"] / r["J"] - 1.0) <= 1e-8 for r in hullish)
    gates["T3a_speed_at_least_g"] = all(r["min_v_minus_g"] >= -1e-9 for r in every)
    gates["T3b_H_le_W_le_F_and_SC_le_W_per_level"] = all(
        r["max_W_minus_F_rel"] <= 1e-9 and r["min_W_minus_H_rel"] >= -1e-9 and r["min_W_minus_SC_rel"] >= -1e-9
        for r in every)
    gates["T4a_record_J_reproduced_1e-3"] = abs(rec["J"] - ga.CERT_J) <= (5e-3 if quick else 1e-3)
    gates["T4b_record_H_matches_arm14"] = abs(rec["H"] - ARM14_H) <= tol
    gates["T4c_apex_J_exact"] = abs(apex["J"] - PI * (1 + 1.5 * APEX_A ** 2)) <= tol
    gates["T5a_C_bogosel_at_least_floor"] = all(runs[tg]["C_bogosel"] >= FLOOR_BOG - 1e-3 for tg in main_tags)
    gates["T5b_C_elementary_at_least_floor"] = (
        all(runs[tg]["C_elementary"] >= FLOOR_ELEM - 1e-3 for tg in main_tags)
        and all(s["C_elementary"] >= FLOOR_ELEM - 3e-3 for s in scan))
    gates["T6_grid_convergence"] = all(
        abs(x[k] - y[k]) <= tol for x, y in ((rec, rec_c), (ridge, ridge_c)) for k in ("J", "H", "W"))
    ok = all(gates.values())
    for k, v in gates.items():
        print("CHECK %s %s" % (k, "pass" if v else "FAIL"))

    R = ridge["H"]
    cW = rec["capture_W"]
    summary = {
        "gates_all_pass": ok,
        "ridge_ceiling_H": R,
        "ridge_J": ridge["J"], "ridge_J_exact": hull_J_exact(1.0),
        "ridge_hoelder_loss": ridge["hoelder_loss"],
        "ridge_lemma_capture": ridge["capture_lemma"], "ridge_H_plus_lemma": ridge["H_plus_lemma"],
        "room_left_for_hoelder_only_floors": R - FLOOR_BOG,
        "outcome_ceiling": ("exhausted" if R < 1.50 else "open") if ok else "gates-failed",
        "record_capture_W": cW, "record_capture_SC": rec["capture_SC"], "record_capture_lemma": rec["capture_lemma"],
        "record_W": rec["W"], "record_H_plus_lemma": rec["H_plus_lemma"],
        "record_nonhull_boundary_fraction": rec["nonhull_boundary_fraction"],
        "outcome_shape": (("sees" if cW >= 0.8 else ("misses" if cW < 0.5 else "mixed")) if cW is not None else None)
        if ok else "gates-failed",
        "best_segment_hull": {"a": A_STAR, "J": runs[hull_tags[3][0]]["J"], "J_exact": hull_J_exact(A_STAR),
                              "H": runs[hull_tags[3][0]]["H"], "H_plus_lemma": runs[hull_tags[3][0]]["H_plus_lemma"]},
        "scan_min_H": best_H, "scan_min_H_plus_lemma": best_HL,
        "min_H_plus_lemma_all_bodies": min([r["H_plus_lemma"] for r in every] + [s["H_plus_lemma"] for s in scan]),
    }
    with open(os.path.join(out, "ridge_shape_results.json"), "w") as fh:
        json.dump({"study": "newton-tall-bodies arm 17a, pre-registered in PREREG-ARM17A.md", "quick": quick,
                   "grids": grids, "runs": runs, "bins": bins_out, "scan": scan, "gates": gates,
                   "summary": summary}, fh, indent=1)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
