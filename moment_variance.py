#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Arm 15 (PREREG-ARM15.md): how much of the record body's Hoelder loss can moment information see?

Setting (as in gap_anatomy.py, arm 14). Body = convex hull of the unit disk (height 0) and points (x, y, z); level
sets S_t = {u >= t}; v = normal speed of the level line (v = -dh_t/dt, h_t the support function); m = w / P with
w = int v dS, P = perimeter; V_t = int (v - m)^2 dS (speed variance along the level line). The proved lemma
F_t - H_t >= 2 m V_t (NOTE-GAP-ANATOMY.md) turns speed variance into cost above the Hoelder term H_t = w^3/P^2.

New inequality measured here (moment-variance bound, PREREG-ARM15.md). For any test function g on the plane, the
transport identity  -d/dt int_{S_t} g dx = int_{dS_t} g v dS  holds, and int (v - m) dS = 0. With g_bar the mean of g
on the level line,
    b_g = int (v - m)(g - g_bar) dS = -d/dt int_{S_t} g dx - m int_{dS_t} g dS,
and for a family g_1..g_n with boundary Gram matrix R_ij = int (g_i - g_bar_i)(g_j - g_bar_j) dS, Cauchy-Schwarz
(projection) gives
    V_t >= B_t := b^T R^+ b.
b depends only on how area moments change in time and on boundary moments, i.e. on quantities a dynamic programme
with a moment state could carry. Families: G1 = {|x|^2} (polar moment about the disk centre), G2 = all monomials of
degree 1..2 (translation invariant), G4 = all monomials of degree 1..4. G1 is in the span of G2, G2 in that of G4, so
B_G1 <= B_G2 <= B_G4 <= V_t at every level.

Measured on the record body: MOM_k = int 2 m B_Gk dt versus the lemma term LEM = int 2 m V_t dt and the Hoelder
loss J - H. That is the ceiling of what moment information can contribute to a Hoelder correction on this body.

Discretisation: each S_t is its circumscribed polygon with K equal-angle normals (as arm 14); every edge carries a
5-point Gauss-Legendre rule (exact for polynomials of degree <= 9 along the edge, so every integral above is exact
for the polygon). v is constant on each edge. Levels: Nt midpoints of (0, zmax).

Usage: python moment_variance.py OUT_DIR
"""
import json
import math
import os
import sys
import time

import numpy as np

import gap_anatomy as ga

PI = math.pi
CERT_J = ga.CERT_J
RUNS = [(4096, 2000), (8192, 4000)]   # (K, Nt): coarse, fine (the fine grid is the result)
CONTROL_RUN = (2048, 400)
APEX_A = 0.4
GL_X, GL_W = np.polynomial.legendre.leggauss(5)
EXPS = [(i, d - i) for d in range(1, 5) for i in range(d, -1, -1)]   # x^i y^j, 1 <= i + j <= 4 (14 monomials)
RCOND = 1e-12


def set_matrices():
    """Each family as a 14 x n matrix of coefficients on the monomials EXPS."""
    n = len(EXPS)
    idx = {e: q for q, e in enumerate(EXPS)}
    t1 = np.zeros((n, 1))
    t1[idx[(2, 0)], 0] = 1.0
    t1[idx[(0, 2)], 0] = 1.0
    deg2 = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    t2 = np.zeros((n, len(deg2)))
    for q, e in enumerate(deg2):
        t2[idx[e], q] = 1.0
    return {"G1": t1, "G2": t2, "G4": np.eye(n)}


SETS = set_matrices()
SET_NAMES = ["G1", "G2", "G4"]


# ---------------------------------------------------------------- level sets (support functions)
def level_arrays(points, K, Nt):
    """Support values HT[j, k] and speeds VT[j, k] at the Nt midpoint levels and at t = 0 and t = zmax.

    Returns (t_mid, HT_mid, VT_mid, h_at_0, h_at_zmax, zmax). Same construction as gap_anatomy.level_sets."""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    pts = points[np.argsort(points[:, 2], kind="stable")]
    z = pts[:, 2]
    starts = np.array([0] + [i for i in range(1, len(z)) if z[i] - z[i - 1] > 1e-12], dtype=int)
    Zl = [0.0] + z[starts].tolist()
    Zarr = np.array(Zl)
    zmax = Zl[-1]
    t_mid = zmax * (np.arange(Nt) + 0.5) / Nt
    tt = np.concatenate([t_mid, [0.0, zmax]])
    th = 2.0 * PI * np.arange(K) / K
    N = np.vstack([np.cos(th), np.sin(th)])
    SgT = np.ascontiguousarray(np.maximum.reduceat(pts[:, :2] @ N, starts, axis=0).T)   # (K, groups)
    HT = np.empty((len(tt), K))
    VT = np.empty((len(tt), K))
    for k in range(K):
        s = [1.0]
        s.extend(SgT[k].tolist())
        hull = ga.upper_hull(Zl, s)
        hz = Zarr[hull]
        hs = np.array([s[i] for i in hull])
        seg = np.searchsorted(hz, tt, side="right") - 1
        np.clip(seg, 0, len(hz) - 2, out=seg)
        slope = (hs[seg + 1] - hs[seg]) / (hz[seg + 1] - hz[seg])
        HT[:, k] = hs[seg] + slope * (tt - hz[seg])
        VT[:, k] = -slope
    return t_mid, HT[:Nt], VT[:Nt], HT[Nt], HT[Nt + 1], zmax


def quad_form(b, R, rcond=RCOND):
    """b^T R^+ b with eigenvalues below rcond * (largest) dropped (R symmetric positive semidefinite)."""
    lam, U = np.linalg.eigh(R)
    top = float(lam.max()) if lam.size else 0.0
    if top <= 0.0:
        return 0.0
    keep = lam > rcond * top
    proj = U[:, keep].T @ b
    return float(np.sum(proj * proj / lam[keep]))


def polygon_nodes(h, cth, sth, cd, sd):
    """Gauss-Legendre nodes (x, y), weights W (K x 5) and clipped edge lengths of the circumscribed polygon."""
    hm = np.roll(h, 1)       # h_{k-1}
    hp = np.roll(h, -1)      # h_{k+1}
    sm = (h * cd - hm) / sd  # tangential coordinate of the vertex shared with edge k-1
    sp = (hp - h * cd) / sd  # ... with edge k+1
    ell = sp - sm
    lc = np.maximum(ell, 0.0)
    mid = 0.5 * (sm + sp)
    s = mid[:, None] + 0.5 * ell[:, None] * GL_X[None, :]
    W = (0.5 * lc)[:, None] * GL_W[None, :]
    x = h[:, None] * cth[:, None] - s * sth[:, None]
    y = h[:, None] * sth[:, None] + s * cth[:, None]
    return x, y, W, lc


def level_quantities(h, v, cth, sth, cd, sd):
    """Per-level P, w, F, polar moment J0, M2 = -dJ0/dt, m, V and the moment bounds B_G1 <= B_G2 <= B_G4 <= V.

    G1 = {|x|^2} about the disk centre (one function, B = b^2 / R). G2 and G4 use monomials in whitened boundary
    coordinates (centred at the boundary mean, rotated to principal axes, unit variance): an affine change of
    variables keeps the spans of all polynomials of degree <= 2 and <= 4, so the bounds are the same as for monomials
    in x, y, but the Gram matrices stay well conditioned on thin level sets."""
    x, y, W, lc = polygon_nodes(h, cth, sth, cd, sd)
    P = float(lc.sum())
    w = float((v * lc).sum())
    F = float((v ** 3 * lc).sum())
    r2 = x * x + y * y
    J0 = 0.25 * float(np.sum(W * h[:, None] * r2))     # polar moment of the polygon (divergence theorem)
    M2 = float(np.sum(W * v[:, None] * r2))             # = -d/dt J0 (transport identity)
    out = {"P": P, "w": w, "F": F, "J0": J0, "M2": M2, "m": 0.0, "V": 0.0}
    for name in SET_NAMES:
        out["B_" + name] = 0.0
    if P <= 1e-14:
        return out
    m = w / P
    d = v - m
    out["m"] = m
    out["V"] = float((d * d * lc).sum())
    Wf = W.ravel()
    xf = x.ravel()
    yf = y.ravel()
    df = np.repeat(d, len(GL_X))
    wd = Wf * df
    # G1: |x|^2 about the disk centre
    r2f = xf * xf + yf * yf
    g1 = r2f - float(Wf @ r2f) / P
    b1 = float(g1 @ wd)
    R1 = float(g1 @ (Wf * g1))
    out["B_G1"] = b1 * b1 / R1 if R1 > 0.0 else 0.0
    # G2, G4: monomials in whitened boundary coordinates
    D = np.vstack([xf - float(Wf @ xf) / P, yf - float(Wf @ yf) / P])
    C = (D * Wf[None, :]) @ D.T / P
    lam, Q = np.linalg.eigh(C)
    if not (lam[0] > 1e-20 * lam[1] and lam[1] > 0.0):
        out["B_G2"] = out["B_G4"] = out["B_G1"]      # degenerate (segment-like) level: keep the valid G1 bound
        return out
    Z = (Q.T @ D) / np.sqrt(lam)[:, None]
    xi, eta = Z[0], Z[1]
    mon = np.empty((xi.size, len(EXPS)))
    for q, (i, j) in enumerate(EXPS):
        mon[:, q] = xi ** i * eta ** j
    mc = mon - ((Wf @ mon) / P)[None, :]
    b = mc.T @ wd
    G = mc.T @ (mc * Wf[:, None])
    for name in ("G2", "G4"):
        T = SETS[name]
        out["B_" + name] = quad_form(T.T @ b, T.T @ G @ T)
    return out


def run_one(points, K, Nt, nbins=20):
    t0 = time.time()
    t_mid, HT, VT, h0, hz, zmax = level_arrays(points, K, Nt)
    dt = zmax / Nt
    th = 2.0 * PI * np.arange(K) / K
    cth, sth = np.cos(th), np.sin(th)
    delta = 2.0 * PI / K
    cd, sd = math.cos(delta), math.sin(delta)
    rows = [level_quantities(HT[j], VT[j], cth, sth, cd, sd) for j in range(Nt)]
    zero = np.zeros(K)
    J0_start = level_quantities(h0, zero, cth, sth, cd, sd)["J0"]
    J0_end = level_quantities(hz, zero, cth, sth, cd, sd)["J0"]
    col = lambda key: np.array([r[key] for r in rows])
    P, w, F, m, V, M2 = col("P"), col("w"), col("F"), col("m"), col("V"), col("M2")
    pos = P > 1e-12
    Hh = np.where(pos, w ** 3 / np.where(pos, P, 1.0) ** 2, 0.0)
    LEM_t = 2.0 * m * V
    B = {n: col("B_" + n) for n in SET_NAMES}
    MOM_t = {n: 2.0 * m * B[n] for n in SET_NAMES}
    tot = lambda a: float(np.sum(a) * dt)
    J, Hs, LEM = tot(F), tot(Hh), tot(LEM_t)
    res = {"K": K, "Nt": Nt, "zmax": zmax, "J": J, "H": Hs, "J_minus_H": J - Hs, "lemma_2mV": LEM,
           "area_integral_w": tot(w), "J0_start": J0_start, "J0_end": J0_end, "int_M2": tot(M2),
           "identity_error": tot(M2) - (J0_start - J0_end)}
    for n in SET_NAMES:
        res["MOM_" + n] = tot(MOM_t[n])
        res["cap_lemma_" + n] = res["MOM_" + n] / LEM if LEM > 1e-12 else None
        res["cap_hoelder_" + n] = res["MOM_" + n] / (J - Hs) if J - Hs > 1e-12 else None
    # order B_G1 <= B_G2 <= B_G4 <= V at every level (theorem; numerical tolerance only)
    tol = 1e-9 * (1.0 + V)
    res["order_ok"] = bool(np.all(B["G1"] <= B["G2"] + tol) and np.all(B["G2"] <= B["G4"] + tol)
                           and np.all(B["G4"] <= V * (1.0 + 1e-6) + 1e-12))
    res["max_B4_over_V"] = float(np.max(np.where(V > 1e-12, B["G4"] / np.where(V > 1e-12, V, 1.0), 0.0)))
    per = Nt // nbins
    bins = []
    for bi in range(nbins):
        sl = slice(bi * per, (bi + 1) * per)
        bins.append({"t_lo": float(t_mid[sl][0] - dt / 2), "t_hi": float(t_mid[sl][-1] + dt / 2),
                     "J": tot(F[sl]), "H": tot(Hh[sl]), "lemma": tot(LEM_t[sl]),
                     "mom_G1": tot(MOM_t["G1"][sl]), "mom_G2": tot(MOM_t["G2"][sl]), "mom_G4": tot(MOM_t["G4"][sl])})
    res["seconds"] = round(time.time() - t0, 1)
    return res, bins


# ---------------------------------------------------------------- main
def main(argv):
    if len(argv) < 2:
        print("usage: moment_variance.py OUT_DIR")
        return 2
    out = argv[1]
    os.makedirs(out, exist_ok=True)
    pts, src = ga.load_record()
    print("BODY images=%d zmax=%.15g source_best_value=%.15f" % (len(pts), pts[:, 2].max(), src["best_value"]))
    sys.stdout.flush()
    runs, fine_bins = {}, None
    for K, Nt in RUNS:
        res, bins = run_one(pts, K, Nt)
        runs["K%d_Nt%d" % (K, Nt)] = res
        fine_bins = bins
        print("RUN K=%d Nt=%d J=%.9f H=%.9f lemma=%.9f MOM_G1=%.9f MOM_G2=%.9f MOM_G4=%.9f idErr=%.2e order_ok=%s "
              "seconds=%s" % (K, Nt, res["J"], res["H"], res["lemma_2mV"], res["MOM_G1"], res["MOM_G2"],
                              res["MOM_G4"], res["identity_error"], res["order_ok"], res["seconds"]))
        sys.stdout.flush()
    fine = runs["K%d_Nt%d" % RUNS[-1]]
    coarse = runs["K%d_Nt%d" % RUNS[0]]
    cone, _ = run_one(ga.cone_points(), *CONTROL_RUN)
    apex, _ = run_one(ga.apex_points(APEX_A), *CONTROL_RUN)
    print("CHECK cone J=%.9f lemma=%.3e MOM_G4=%.3e" % (cone["J"], cone["lemma_2mV"], cone["MOM_G4"]))
    print("CHECK apex J=%.9f lemma=%.9f (exact %.9f) cap_G1=%.6f cap_G2=%.6f cap_G4=%.6f" % (
        apex["J"], apex["lemma_2mV"], PI * APEX_A ** 2, apex["cap_lemma_G1"], apex["cap_lemma_G2"],
        apex["cap_lemma_G4"]))

    gates = {}
    gates["M1_J_reproduced_2e-3"] = abs(fine["J"] - CERT_J) <= 2e-3
    gates["M2_area_integral_pi_1e-3"] = abs(fine["area_integral_w"] - PI) <= 1e-3
    gates["M3_transport_identity_2e-3"] = abs(fine["identity_error"]) <= 2e-3 and abs(coarse["identity_error"]) <= 2e-3
    gates["M4_order_G1_G2_G4_V"] = fine["order_ok"] and coarse["order_ok"] and cone["order_ok"] and apex["order_ok"]
    gates["M5_cone_zero_1e-9"] = (abs(cone["J"] - PI) <= 2e-3 and abs(cone["lemma_2mV"]) <= 1e-9
                                  and abs(cone["MOM_G4"]) <= 1e-9)
    gates["M6_apex_capture_1_1e-3"] = (abs(apex["lemma_2mV"] / (PI * APEX_A ** 2) - 1.0) <= 2e-3
                                       and all(abs(apex["cap_lemma_" + n] - 1.0) <= 1e-3 for n in SET_NAMES))
    gates["M7_grid_convergence"] = (abs(fine["J"] - coarse["J"]) <= 2e-3
                                    and abs(fine["MOM_G2"] - coarse["MOM_G2"]) <= 0.01 * max(fine["lemma_2mV"], 1e-3) + 1e-4)
    ok = all(gates.values())
    for k, v in gates.items():
        print("CHECK %s %s" % (k, "pass" if v else "FAIL"))
    fmt = lambda x: "nan" if x is None else "%.4f" % x
    print("SUMMARY gates_all_pass=%s J=%.9f H=%.9f J_minus_H=%.9f lemma=%.9f" % (
        ok, fine["J"], fine["H"], fine["J_minus_H"], fine["lemma_2mV"]))
    print("SUMMARY MOM_G1=%.9f MOM_G2=%.9f MOM_G4=%.9f" % (fine["MOM_G1"], fine["MOM_G2"], fine["MOM_G4"]))
    print("SUMMARY capture_of_lemma G1=%s G2=%s G4=%s  capture_of_hoelder G1=%s G2=%s G4=%s" % (
        fmt(fine["cap_lemma_G1"]), fmt(fine["cap_lemma_G2"]), fmt(fine["cap_lemma_G4"]),
        fmt(fine["cap_hoelder_G1"]), fmt(fine["cap_hoelder_G2"]), fmt(fine["cap_hoelder_G4"])))
    for b in fine_bins:
        print("BIN t=[%.2f,%.2f] J=%.5f H=%.5f lemma=%.5f G1=%.5f G2=%.5f G4=%.5f" % (
            b["t_lo"], b["t_hi"], b["J"], b["H"], b["lemma"], b["mom_G1"], b["mom_G2"], b["mom_G4"]))
    with open(os.path.join(out, "moment_variance_results.json"), "w") as fh:
        json.dump({"runs": runs, "bins_fine": fine_bins, "cone_control": cone, "apex_control": apex,
                   "gates": gates, "gates_all_pass": ok, "certified_J": CERT_J}, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
