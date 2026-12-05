#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Arm 14 (PREREG-ARM14.md): where does the gap between the proved floor 1.459 and the record body 2.1398 live?

Body = convex hull of the unit disk (height 0) and points (x, y, z); u = its upper surface over the disk; level
sets S_t = {u >= t} are the cross sections of the body at height t.

Exact tool: the support function of S_t in direction n is the upper concave envelope, at height t, of the points
(0, 1) (the disk) and (z_i, n . p_i). So h_t(n) is piecewise linear in t and the boundary speed
v(n) = -dh_t/dt is its negative slope. The level set is represented by its circumscribed polygon with K equally
spaced normals; edge lengths l_k = (h_{k-1} + h_{k+1} - 2 h_k cos d) / sin d, area A = (1/2) sum h_k l_k,
perimeter P = sum l_k, w = -A' = sum v_k l_k (exact for fixed normals), and
F_t = sum v_k^3 l_k  (integral of v^3 dS over the level line).

Per level t (weights dt, midpoint rule), the chain of relaxations behind the floor (COUPLED-BOUND.md):
  J = int F_t dt   (the body's own cost; the frame is an equality for a real body)
  H = int w^3 / P^2 dt                      (Hoelder, true perimeter)
  C = int w^3 / min(U(A), t w + 2A)^2 dt    (perimeter bounds; U = Bogosel's Pmax, or the elementary min(4+2A, 2 pi))
  floor = 1.459                             (minimum over all area paths)
J - floor = (J - H) + (H - C) + (C - floor): Hoelder loss, perimeter-bound loss, path-minimisation loss.
Also the lemma of NOTE-GAP-ANATOMY.md: F_t - H_t >= 2 m V_t with m = w/P and V_t = sum (v - m)^2 l.

Usage: python gap_anatomy.py OUT_DIR
"""
import json
import math
import os
import sys
import time

import numpy as np

PI = math.pi
CERT_J = 2.13980345235297630          # certified record (GRADE-RUN8.md)
FLOOR = 1.459                         # proved floor (GRADE-FLOOR-VERIFY-SPLIT.md)
UP = 1.0 + 1e-12
BODY_PATH = os.path.join("results3", "newton-lz-v1", "runs", "lz-free-s0.json")
RUNS = [(8192, 2000), (32768, 8000)]   # (K normals, Nt levels): coarse, fine
CONTROL_RUN = (8192, 2000)
APEX_A = 0.4                           # offset-apex control: J = pi (1 + 1.5 a^2) exactly


# ---------------------------------------------------------------- the body
def images_d2(params):
    """The images of (rho, phi, z) rows under D_2, the same rule as Sym.images(k=2) of newton_hull.py."""
    out = []
    for rho, phi, z in params:
        seen = []
        for m in range(2):
            for s in (1, -1):
                a = s * phi + PI * m
                x, y = rho * math.cos(a), rho * math.sin(a)
                if any(abs(x - u) < 1e-11 and abs(y - v) < 1e-11 for u, v in seen):
                    continue
                seen.append((x, y))
                out.append((x, y, z))
    return np.array(out, dtype=float).reshape(-1, 3)


def load_record(path=BODY_PATH):
    with open(path) as fh:
        d = json.load(fh)
    return images_d2(d["best_params"]), d


# ---------------------------------------------------------------- level sets
def upper_hull(Z, s):
    """Indices of the upper concave envelope of points (Z[i], s[i]), Z strictly increasing."""
    h = []
    for i in range(len(Z)):
        while len(h) >= 2:
            a, b = h[-2], h[-1]
            if (Z[b] - Z[a]) * (s[i] - s[a]) - (s[b] - s[a]) * (Z[i] - Z[a]) >= 0.0:
                h.pop()
            else:
                break
        h.append(i)
    return h


def level_sets(points, K, Nt, chunk=256):
    """Moments of the level-line speed on a midpoint grid of Nt levels in (0, zmax).

    Returns dict: t, dt, zmax, P (perimeter), A (area), S1 (= w), S2, S3 (sums of v^2 l and v^3 l)."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    pts = points[np.argsort(points[:, 2], kind="stable")]
    z = pts[:, 2]
    starts = np.array([0] + [i for i in range(1, len(z)) if z[i] - z[i - 1] > 1e-12], dtype=int)
    Zl = [0.0] + z[starts].tolist()
    Zarr = np.array(Zl)
    zmax = Zl[-1]
    xy = pts[:, :2]
    t = zmax * (np.arange(Nt) + 0.5) / Nt
    delta = 2.0 * PI / K
    cd, sd = math.cos(delta), math.sin(delta)
    P = np.zeros(Nt)
    A = np.zeros(Nt)
    S1 = np.zeros(Nt)
    S2 = np.zeros(Nt)
    S3 = np.zeros(Nt)
    for k0 in range(0, K, chunk):
        k1 = min(k0 + chunk, K)
        ks = np.arange(k0 - 1, k1 + 1)                       # one halo direction on each side
        th = 2.0 * PI * ks / K
        N = np.vstack([np.cos(th), np.sin(th)])
        Sall = xy @ N                                        # (npts, m)
        SgT = np.ascontiguousarray(np.maximum.reduceat(Sall, starts, axis=0).T)   # (m, G)
        m = len(ks)
        H = np.empty((m, Nt))
        V = np.empty((m, Nt))
        for j in range(m):
            s = [1.0]
            s.extend(SgT[j].tolist())
            hull = upper_hull(Zl, s)
            hz = Zarr[hull]
            hs = np.array([s[i] for i in hull])
            seg = np.searchsorted(hz, t, side="right") - 1
            np.clip(seg, 0, len(hz) - 2, out=seg)
            slope = (hs[seg + 1] - hs[seg]) / (hz[seg + 1] - hz[seg])
            H[j] = hs[seg] + slope * (t - hz[seg])
            V[j] = -slope
        ell = (H[:-2] + H[2:] - 2.0 * cd * H[1:-1]) / sd
        Hm, Vm = H[1:-1], V[1:-1]
        P += ell.sum(axis=0)
        A += 0.5 * (Hm * ell).sum(axis=0)
        S1 += (Vm * ell).sum(axis=0)
        S2 += (Vm * Vm * ell).sum(axis=0)
        S3 += (Vm * Vm * Vm * ell).sum(axis=0)
    return {"t": t, "dt": zmax / Nt, "zmax": zmax, "P": P, "A": A, "S1": S1, "S2": S2, "S3": S3}


# ---------------------------------------------------------------- perimeter bounds (coupled_bound.py)
def _family(m, t):
    th2 = (2.0 * PI - t) / (m - 1)
    return 0.5 * (math.sin(t) + (m - 1) * math.sin(th2)), 2.0 * math.sin(t / 2.0) + 2.0 * (m - 1) * math.sin(th2 / 2.0)


def pmax_upper(a, m_cap=4000):
    """Upper bound on the largest perimeter of a convex subset of the unit disk with area a (Bogosel, arXiv:2402.05648,
    Theorem 6), as written in coupled_bound.py: polygons with m - 1 equal central angles and one angle t."""
    if a <= 0.0:
        return 4.0 * UP
    target = a * (1.0 + 1e-12)
    if _family(m_cap, 2.0 * PI / m_cap)[0] < target:
        return 2.0 * PI * UP
    lo, hi = 2, m_cap
    while lo < hi:
        mid = (lo + hi) // 2
        if _family(mid, 2.0 * PI / mid)[0] >= target:
            hi = mid
        else:
            lo = mid + 1
    m = lo
    t_lo, t_hi = 0.0, 2.0 * PI / m
    for _ in range(200):
        tm = 0.5 * (t_lo + t_hi)
        if _family(m, tm)[0] >= target:
            t_hi = tm
        else:
            t_lo = tm
    return min(_family(m, t_hi)[1] * UP, 2.0 * PI * UP)


def u_elem(a):
    return np.minimum(4.0 + 2.0 * np.asarray(a), 2.0 * PI) * UP


# ---------------------------------------------------------------- the chain
def analyze(lv, with_bog=True, nbins=100):
    t, dt = lv["t"], lv["dt"]
    P, A, w, S2, S3 = lv["P"], lv["A"], lv["S1"], lv["S2"], lv["S3"]
    pos = P > 1e-12
    Ps = np.where(pos, P, 1.0)
    F_t = S3
    H_t = np.where(pos, w ** 3 / Ps ** 2, 0.0)
    m_t = np.where(pos, w / Ps, 0.0)
    V_t = np.where(pos, S2 - w * w / Ps, 0.0)
    cpl = t * w + 2.0 * A
    Ue = u_elem(A)
    Ub = np.minimum(np.array([pmax_upper(float(a)) for a in A]), Ue) if with_bog else Ue

    def cost(U):
        den = np.minimum(U, cpl)
        okd = den > 1e-12
        return np.where(okd, w ** 3 / np.where(okd, den, 1.0) ** 2, 0.0)

    Cb, Ce, Cc = cost(Ub), cost(Ue), cost(cpl)
    LEM_t = 2.0 * m_t * V_t
    tot = lambda x: float(np.sum(x) * dt)
    J, H, Cbog, Celem, Ccpl, LEM = tot(F_t), tot(H_t), tot(Cb), tot(Ce), tot(Cc), tot(LEM_t)
    res = {"J": J, "H": H, "C_bogosel": Cbog, "C_elementary": Celem, "C_coupling_only": Ccpl,
           "lemma_2mV": LEM, "J_minus_H": J - H, "H_minus_C": H - Cbog, "C_minus_floor": Cbog - FLOOR,
           "area_integral_w": tot(w), "A_first": float(A[0]), "P_first": float(P[0]),
           "max_P_over_cpl": float(np.max(np.where(cpl > 1e-12, P / np.where(cpl > 1e-12, cpl, 1.0), 0.0))),
           "max_P_over_Ubog": float(np.max(P / Ub)),
           "min_F_minus_H_rel": float(np.min((F_t - H_t) / (F_t + 1e-12))),
           "max_ratio_J_over_H": J / H if H > 0 else None,
           "mean_rel_spread": float(np.sum(np.where(pos, V_t / np.maximum(m_t * m_t * Ps, 1e-300), 0.0)) * dt)}
    gap = J - FLOOR
    res["gap"] = gap
    res["share_hoelder"] = (J - H) / gap
    res["share_perimeter"] = (H - Cbog) / gap
    res["share_path"] = (Cbog - FLOOR) / gap
    shares = {"hoelder": res["share_hoelder"], "perimeter": res["share_perimeter"], "path": res["share_path"]}
    res["lead"] = max(shares, key=shares.get)
    res["lemma_capture"] = LEM / (J - H) if J - H > 1e-12 else None
    # bins of consecutive levels
    n = len(t)
    per = n // nbins
    bins = []
    for b in range(nbins):
        sl = slice(b * per, (b + 1) * per)
        bins.append({"t_lo": float(t[sl][0] - dt / 2), "t_hi": float(t[sl][-1] + dt / 2),
                     "A": float(np.mean(A[sl])), "P": float(np.mean(P[sl])), "w": float(np.mean(w[sl])),
                     "P_over_cpl": float(np.mean(P[sl] / np.maximum(cpl[sl], 1e-12))),
                     "J": float(np.sum(F_t[sl]) * dt), "H": float(np.sum(H_t[sl]) * dt),
                     "C": float(np.sum(Cb[sl]) * dt), "lemma": float(np.sum(LEM_t[sl]) * dt)})
    return res, bins


def run_one(points, K, Nt, with_bog=True):
    t0 = time.time()
    lv = level_sets(points, K, Nt)
    res, bins = analyze(lv, with_bog=with_bog)
    res.update({"K": K, "Nt": Nt, "zmax": lv["zmax"], "seconds": round(time.time() - t0, 1)})
    return res, bins


def cone_points():
    return np.array([[0.0, 0.0, 1.0]])


def apex_points(a=APEX_A):
    return np.array([[a, 0.0, 1.0]])


# ---------------------------------------------------------------- main
def main(argv):
    if len(argv) < 2:
        print("usage: gap_anatomy.py OUT_DIR")
        return 2
    out = argv[1]
    os.makedirs(out, exist_ok=True)
    pts, src = load_record()
    print("BODY images=%d zmax=%.15g rho_max=%.6f source_best_value=%.15f" % (
        len(pts), pts[:, 2].max(), float(np.max(np.hypot(pts[:, 0], pts[:, 1]))), src["best_value"]))
    sys.stdout.flush()
    runs, fine_bins = {}, None
    for K, Nt in RUNS:
        res, bins = run_one(pts, K, Nt)
        runs["K%d_Nt%d" % (K, Nt)] = res
        fine_bins = bins
        print("RUN K=%d Nt=%d J=%.9f H=%.9f C_bog=%.9f C_elem=%.9f C_cpl=%.9f lemma=%.9f seconds=%s" % (
            K, Nt, res["J"], res["H"], res["C_bogosel"], res["C_elementary"], res["C_coupling_only"],
            res["lemma_2mV"], res["seconds"]))
        sys.stdout.flush()
    fine = runs["K%d_Nt%d" % RUNS[-1]]
    coarse = runs["K%d_Nt%d" % RUNS[0]]
    cone, _ = run_one(cone_points(), *CONTROL_RUN)
    apex, _ = run_one(apex_points(), *CONTROL_RUN, with_bog=False)
    print("CHECK cone J=%.9f (pi=%.9f) J/H=%.12f C_bog=%.6f" % (cone["J"], PI, cone["J"] / cone["H"], cone["C_bogosel"]))
    print("CHECK apex a=%.2f J=%.9f (exact %.9f) lemma=%.9f (exact %.9f)" % (
        APEX_A, apex["J"], PI * (1 + 1.5 * APEX_A ** 2), apex["lemma_2mV"], PI * APEX_A ** 2))

    gates = {}
    gates["G1_J_reproduced_1e-3"] = abs(fine["J"] - CERT_J) <= 1e-3
    gates["G2_area_integral_pi_5e-4"] = abs(fine["area_integral_w"] - PI) <= 5e-4
    gates["G3a_hoelder_holds_per_level"] = fine["min_F_minus_H_rel"] >= -1e-8
    gates["G3b_coupling_P_le_tw_2A_1e-4"] = fine["max_P_over_cpl"] <= 1.0 + 1e-4
    gates["G3c_P_le_Ubog_1e-5"] = fine["max_P_over_Ubog"] <= 1.0 + 1e-5
    gates["G4a_cone_J_pi_1e-3"] = abs(cone["J"] - PI) <= 1e-3
    gates["G4b_cone_J_over_H_1e-6"] = abs(cone["J"] / cone["H"] - 1.0) <= 1e-6
    gates["G4c_apex_J_exact_1e-3"] = abs(apex["J"] - PI * (1 + 1.5 * APEX_A ** 2)) <= 1e-3
    gates["G4d_apex_lemma_exact_2e-3"] = abs(apex["lemma_2mV"] / (PI * APEX_A ** 2) - 1.0) <= 2e-3
    gates["G5_path_cost_at_least_floor"] = fine["C_bogosel"] >= FLOOR - 1e-3
    gates["G6_body_150_images_height_1"] = len(pts) == 150 and abs(float(pts[:, 2].max()) - 1.0) <= 1e-9
    gates["G7_grid_convergence_2e-3"] = abs(fine["J"] - coarse["J"]) <= 2e-3
    ok = all(gates.values())
    for k, v in gates.items():
        print("CHECK %s %s" % (k, "pass" if v else "FAIL"))
    print("SUMMARY gates_all_pass=%s J=%.9f H=%.9f C_bog=%.9f floor=%.3f gap=%.9f" % (
        ok, fine["J"], fine["H"], fine["C_bogosel"], FLOOR, fine["gap"]))
    print("SUMMARY shares hoelder=%.4f perimeter=%.4f path=%.4f lead=%s lemma_capture=%.4f" % (
        fine["share_hoelder"], fine["share_perimeter"], fine["share_path"], fine["lead"],
        fine["lemma_capture"] if fine["lemma_capture"] is not None else float("nan")))
    print("SUMMARY C_elem=%.9f C_cpl_only=%.9f mean_rel_spread=%.6f" % (
        fine["C_elementary"], fine["C_coupling_only"], fine["mean_rel_spread"]))
    for b in fine_bins[::10]:
        print("PATH t=[%.2f,%.2f] A=%.4f P=%.4f w=%.4f P/cpl=%.4f J=%.5f H=%.5f C=%.5f lemma=%.5f" % (
            b["t_lo"], b["t_hi"], b["A"], b["P"], b["w"], b["P_over_cpl"], b["J"], b["H"], b["C"], b["lemma"]))
    with open(os.path.join(out, "gap_anatomy_results.json"), "w") as fh:
        json.dump({"runs": runs, "bins_fine": fine_bins, "cone_control": cone, "apex_control": apex,
                   "gates": gates, "gates_all_pass": ok, "certified_J": CERT_J, "floor": FLOOR}, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
