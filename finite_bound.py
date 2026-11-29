#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 12 of newton-tall-bodies (FINITE-BOUND.md): a lower bound for the minimal resistance
F(u) = int_D 1 / (1 + |grad u|^2) dx of Newton's classical problem at finite height M, over all
concave u on the unit disk D with 0 <= u <= M.

FINITE-BOUND.md proves, with m = max u, A(t) = |{u >= t}| and w = -A'(t),

    F(u) >= A(m) + int_0^m Psi(t, A(t), w(t)) dt,
    Psi(t, a, w) = max( G(U(a), w), G(t w + 2 a, w) ),   G(L, w) = L phi(w / L),
    phi(x) = x^3 / (1 + x^2) for x <= 1 and x - 1/2 for x >= 1 (convex envelope),

where U >= Pmax (largest perimeter of a convex subset of D with area a). This file bounds the
infimum of the right-hand side over all area paths by a dynamic programme over a height grid and
an area grid (Lemma F3), in float arithmetic with a stated rounding margin (not interval
arithmetic). With U(a) = 2 sqrt(pi a) (the disk, NOT an upper bound for Pmax) and no coupling, the
same programme approximates Newton's radial minimum from below; that is a check, never a claim.

Usage: python finite_bound.py --out-dir OUT [--quick]
Prints RUN / PATH / HEIGHT lines and a SUMMARY line; writes OUT/finite_results.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np

import coupled_bound as cb

PI = math.pi
SAFETY = 1e-9            # reported bound = computed DP value * (1 - SAFETY)
A_PAD = 1e-13            # absolute area pad for Bogosel's bound (REVIEW-RESPONSE.md, item R1)

HEIGHTS = [0.7, 1.0, 1.5, 3.0]
# (height steps N, area cells Mg). A path can lose up to about N * pi / Mg of area to rounding
# (FINITE-BOUND.md, "Grid loss"), so the area grid is 80 times finer than the height grid.
GRIDS = [(25, 2000), (50, 4000), (100, 8000)]
# Best published values (upper bounds; Wachsmuth, arXiv:2511.09177, Tables 1-2, restricted runs).
BEST_KNOWN = {0.7: 1.545460647, 1.0: 1.137729313, 1.5: 0.699881606}


# ---------------------------------------------------------------------------------------------
# the integrand
# ---------------------------------------------------------------------------------------------
def phi_env(x):
    """Convex envelope of g^3/(1+g^2) on [0, inf): itself on [0, 1], then the tangent x - 1/2."""
    x = np.asarray(x, dtype=float)
    xc = np.minimum(x, 1.0)
    return np.where(x <= 1.0, xc ** 3 / (1.0 + xc * xc), x - 0.5)


def G(L, w):
    """Perspective L * phi_env(w / L); G(0, w) = w (the limit); G(L, 0) = 0."""
    L = np.asarray(L, dtype=float)
    w = np.asarray(w, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        Ls = np.where(L > 0.0, L, 1.0)
        x = np.where(L > 0.0, w / Ls, np.inf)
        xc = np.minimum(x, 1.0)
        val = np.where(x <= 1.0, L * xc ** 3 / (1.0 + xc * xc), w - 0.5 * L)
    return np.where(w > 0.0, val, 0.0)


def psi(t, a, w, U, coupling=True):
    """Lower bound for the cost density at height t with area a, area speed w, perimeter bound U."""
    g1 = G(U, w)
    if not coupling:
        return g1
    return np.maximum(g1, G(t * w + 2.0 * a, w))


# scalar reference versions (written separately, for the tests)
def G_scalar(L, w):
    if w <= 0.0:
        return 0.0
    if L <= 0.0:
        return w
    x = w / L
    if x <= 1.0:
        return L * x ** 3 / (1.0 + x * x)
    return w - 0.5 * L


def psi_scalar(t, a, w, U, coupling=True):
    v = G_scalar(U, w)
    if coupling:
        v = max(v, G_scalar(t * w + 2.0 * a, w))
    return v


def edge_cost_scalar(dt, t1, aj, ajm1, ak, Uj, coupling=True):
    """Cell [t1 - dt, t1] below the top, A(t0) in (ajm1, aj], A(t1) <= ak."""
    drop = max(0.0, ajm1 - ak)
    return dt * psi_scalar(t1, aj, drop / dt, Uj, coupling)


def term_cost_scalar(dt, t1, aj, ajm1, Uj, coupling=True):
    """Top m in [t1 - dt, t1], A(t0) in (ajm1, aj]: lower bound for int_{t0}^m Psi + A(m)."""
    return dt * psi_scalar(t1, aj, ajm1 / dt, Uj, coupling)


# ---------------------------------------------------------------------------------------------
# perimeter functions on the area grid
# ---------------------------------------------------------------------------------------------
def u_elem(a):
    return cb.u_elem(a)


def u_bogosel(a):
    """Bogosel's Pmax at a + A_PAD (Pmax is nondecreasing), capped by the elementary bound."""
    a = np.asarray(a, dtype=float)
    vals = np.array([cb.pmax_upper(float(x) + A_PAD) if x > 0.0 else 4.0 * cb.UP for x in a])
    return np.minimum(vals, cb.u_elem(a))


def u_disk(a):
    """Perimeter of the centred disk of area a. NOT an upper bound for Pmax: checks only."""
    a = np.asarray(a, dtype=float)
    return 2.0 * np.sqrt(PI * a)


U_KINDS = {"elem": u_elem, "bogosel": u_bogosel, "disk": u_disk}


def height_grid(Mh: float, N: int) -> np.ndarray:
    t = Mh * (np.arange(N + 1, dtype=float) / N)
    t[-1] = Mh
    return t


# ---------------------------------------------------------------------------------------------
# the dynamic programme (Lemma F3)
# ---------------------------------------------------------------------------------------------
def dp(Mh: float, N: int, Mg: int, U_of_grid, coupling=True):
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U_of_grid(a), dtype=float)
    t = height_grid(Mh, N)
    V = np.full(Mg + 1, np.inf)
    V[Mg] = 0.0                                  # A(0) = pi lies in (a[Mg-1], a[Mg]]
    best, best_at = math.inf, None
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt = t1 - t0
        term = dt * psi(t1, a, am1 / dt, U, coupling)     # top inside [t_i, t_(i+1)]
        cand = V + term
        k = int(np.argmin(cand))
        if cand[k] < best:
            best, best_at = float(cand[k]), (i, k)
        if i == N - 1:
            break
        new = np.full(Mg + 1, np.inf)
        for d in range(0, Mg + 1):               # j = k + d (every transition, no band)
            n = Mg + 1 - d
            aj, ajm1, Uj, Vj = a[d:], am1[d:], U[d:], V[d:]
            ak = a[:n]
            drop = np.maximum(0.0, ajm1 - ak)
            cost = dt * psi(t1, aj, drop / dt, Uj, coupling)
            np.minimum(new[:n], Vj + cost, out=new[:n])
        V = new
    return {"Mh": Mh, "N": N, "Mg": Mg, "coupling": coupling, "dp_value": best,
            "bound_lo": best * (1.0 - SAFETY), "top_cell": best_at[0] if best_at else None,
            "top_area_index": best_at[1] if best_at else None}


def path_cost(Mh: float, N: int, Mg: int, U_of_grid, A_of_t, coupling=True):
    """Discrete cost of the index path of an explicit body whose top is at height Mh."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U_of_grid(a), dtype=float)
    t = height_grid(Mh, N)
    idx = [int(np.searchsorted(a, min(A_of_t(float(x)), PI), side="left")) for x in t[:N]]
    total, monotone = 0.0, True
    for i in range(N - 1):
        j, k = idx[i], idx[i + 1]
        if k > j:
            monotone = False
        dt = float(t[i + 1] - t[i])
        total += edge_cost_scalar(dt, float(t[i + 1]), a[j], am1[j], a[k], U[j], coupling)
    dt = float(t[N] - t[N - 1])
    j = idx[N - 1]
    total += term_cost_scalar(dt, float(t[N]), a[j], am1[j], U[j], coupling)
    return {"cost": total, "monotone": monotone, "start_index": idx[0]}


# ---------------------------------------------------------------------------------------------
# reference bodies
# ---------------------------------------------------------------------------------------------
def _z_of_p(p, C):
    return C * (0.75 * p ** 4 + p * p - math.log(p) - 1.75)


def newton_radial(Mh: float):
    """Newton's radial minimiser of height Mh: profile r(p) = C (1+p^2)^2 / p, depth z(p) from the
    front, slope p from 1 (edge of the flat front, radius r0 = 4C) to P (rim, r = 1)."""
    def ratio(P):
        return P * (0.75 * P ** 4 + P * P - math.log(P) - 1.75) / (1 + P * P) ** 2
    lo, hi = 1.0, 2.0
    while ratio(hi) < Mh:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ratio(mid) < Mh:
            lo = mid
        else:
            hi = mid
    P = 0.5 * (lo + hi)
    C = P / (1 + P * P) ** 2
    r0 = 4 * C
    side = 0.75 * (P ** 4 - 1) + 2.5 * (P * P - 1) + math.log(P) + 0.5 / (P * P) - 0.5
    F = PI * r0 * r0 + 2 * PI * C * C * side
    return {"M": Mh, "P": P, "C": C, "r0": r0, "F": F}


def radial_area_fn(rad):
    C, P, Mh = rad["C"], rad["P"], rad["M"]

    def A(t):
        z = Mh - t                                 # depth below the flat front
        if z <= 0.0:
            return PI * rad["r0"] ** 2
        lo, hi = 1.0, P
        if _z_of_p(hi, C) <= z:
            return PI
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if _z_of_p(mid, C) < z:
                lo = mid
            else:
                hi = mid
        p = 0.5 * (lo + hi)
        r = min(1.0, C * (1 + p * p) ** 2 / p)
        return PI * r * r
    return A


def radial_F_quadrature(rad, n=4000):
    """F of the radial body by direct quadrature over p (independent check of the closed form)."""
    C, P = rad["C"], rad["P"]
    x, wts = np.polynomial.legendre.leggauss(64)
    edges = np.linspace(1.0, P, n // 64 + 2)
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        p = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
        r = C * (1 + p * p) ** 2 / p
        drdp = C * (1 + p * p) * (3 * p * p - 1) / (p * p)
        tot += 0.5 * (hi - lo) * float(np.sum(wts * 2 * PI * r / (1 + p * p) * drdp))
    return PI * rad["r0"] ** 2 + tot


def cone_area_fn(Mh):
    return lambda t: PI * max(0.0, 1.0 - t / Mh) ** 2


# ---------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    T0 = time.time()
    grids = [(10, 800), (20, 1600)] if args.quick else GRIDS
    heights = [1.0] if args.quick else HEIGHTS
    res = {"study": "newton-tall-bodies arm 12, pre-registered in FINITE-BOUND.md",
           "constants": {"SAFETY": SAFETY, "A_PAD": A_PAD, "UP": cb.UP},
           "best_known": {str(k): v for k, v in BEST_KNOWN.items()}, "heights": {}}
    Ucache = {}

    def Ufn(kind, Mg):
        key = (kind, Mg)
        if key not in Ucache:
            arr = np.asarray(U_KINDS[kind](cb.area_grid(Mg)), dtype=float)
            Ucache[key] = arr
        arr = Ucache[key]
        return lambda a: arr

    reasons = []
    per_height = {}
    for Mh in heights:
        rad = newton_radial(Mh)
        rad["F_quadrature"] = radial_F_quadrature(rad)
        upper = min(BEST_KNOWN.get(Mh, math.inf), rad["F"], PI / (1 + Mh * Mh))
        H = {"radial": rad, "upper_ref": upper, "runs": [], "paths": {}}
        print("HEIGHT", Mh, "radial_F=%.9f" % rad["F"], "quad=%.9f" % rad["F_quadrature"],
              "upper_ref=%.9f" % upper, flush=True)
        if abs(rad["F"] - rad["F_quadrature"]) > 1e-8:
            reasons.append(f"M={Mh}: radial closed form and quadrature differ")
        for (N, Mg) in grids:
            for kind, cpl in (("elem", True), ("bogosel", True)):
                t1 = time.time()
                r = dp(Mh, N, Mg, Ufn(kind, Mg), cpl)
                r.update(U=kind, seconds=round(time.time() - t1, 1))
                H["runs"].append(r)
                print("RUN", Mh, kind, N, Mg, "coupling=%s" % cpl, "bound_lo=%.9f" % r["bound_lo"],
                      "s=%.1f" % r["seconds"], flush=True)
                _dump(args.out_dir, res, H, Mh)
        N, Mg = grids[-1]
        for kind, cpl in (("elem", False), ("bogosel", False), ("disk", False)):
            t1 = time.time()
            r = dp(Mh, N, Mg, Ufn(kind, Mg), cpl)
            r.update(U=kind, seconds=round(time.time() - t1, 1))
            H["runs"].append(r)
            print("RUN", Mh, kind, N, Mg, "coupling=%s" % cpl, "bound_lo=%.9f" % r["bound_lo"],
                  "s=%.1f" % r["seconds"], flush=True)
        for name, prof, val in (("radial", radial_area_fn(rad), rad["F"]),
                                ("cone", cone_area_fn(Mh), PI / (1 + Mh * Mh))):
            for kind, cpl in (("elem", True), ("bogosel", True), ("disk", False)):
                pc = path_cost(Mh, N, Mg, Ufn(kind, Mg), prof, cpl)
                ok = bool(pc["monotone"] and pc["cost"] <= val + 1e-9)
                H["paths"][f"{name}_{kind}"] = {**pc, "true_F": val, "ok": ok}
                print("PATH", Mh, name, kind, "cost=%.9f" % pc["cost"], "true_F=%.9f" % val,
                      "ok=%s" % ok, flush=True)
                if not ok:
                    reasons.append(f"M={Mh}: {name} path with U={kind} costs more than its true F")
        fin = {(r["U"], r["coupling"]): r["bound_lo"] for r in H["runs"]
               if (r["N"], r["Mg"]) == grids[-1]}
        disk = fin[("disk", False)]
        if not (disk <= rad["F"] + 1e-9):
            reasons.append(f"M={Mh}: disk DP above Newton's radial value")
        if not (disk >= 0.80 * rad["F"]):
            reasons.append(f"M={Mh}: disk DP below 0.80 x radial value (gross grid loss or a bug)")
        for r in H["runs"]:
            if r["U"] != "disk" and r["bound_lo"] > upper:
                reasons.append(f"M={Mh}: a bound exceeds the best known body: contradiction")
        if fin[("bogosel", True)] + 1e-12 < fin[("elem", True)]:
            reasons.append(f"M={Mh}: Bogosel bound below elementary bound")
        if fin[("elem", True)] + 1e-12 < fin[("elem", False)]:
            reasons.append(f"M={Mh}: coupled bound below uncoupled bound")
        elem_seq = [r["bound_lo"] for r in H["runs"] if r["U"] == "elem" and r["coupling"]]
        best_elem = max(elem_seq)
        best_bog = max(r["bound_lo"] for r in H["runs"] if r["U"] == "bogosel" and r["coupling"])
        per_height[str(Mh)] = {
            "elem_best": best_elem, "bogosel_best": best_bog,
            "uncoupled_elem": fin[("elem", False)], "uncoupled_bogosel": fin[("bogosel", False)],
            "disk_check": disk, "radial_F": rad["F"], "upper_ref": upper,
            "ratio_bogosel_to_upper": best_bog / upper,
            "elem_increases_with_grid": all(x < y for x, y in zip(elem_seq, elem_seq[1:])),
        }
        H["summary"] = per_height[str(Mh)]
        _dump(args.out_dir, res, H, Mh)

    consistency = "ok" if not reasons else "fail: " + "; ".join(reasons)
    s1 = per_height.get("1.0", {})
    summary = {"consistency": consistency, "per_height": per_height}
    if not args.quick:
        summary.update({
            "PFa_bogosel_M1_gt_0.95": s1.get("bogosel_best", 0) > 0.95,
            "PFb_ratio_M0.7_gt_ratio_M1.5": per_height["0.7"]["ratio_bogosel_to_upper"]
            > per_height["1.5"]["ratio_bogosel_to_upper"],
            "PFc_coupling_gain_M1_ge_0.02": s1.get("bogosel_best", 0) - s1.get("uncoupled_bogosel", 0) >= 0.02,
            "PFd_elem_increases_with_grid_all": all(v["elem_increases_with_grid"] for v in per_height.values()),
            "PFe_disk_within_5pct_of_radial_all": all(v["disk_check"] >= 0.95 * v["radial_F"]
                                                      for v in per_height.values()),
        })
    res["summary"] = summary
    res["elapsed_s"] = round(time.time() - T0, 1)
    _dump(args.out_dir, res, None, None)
    print("SUMMARY " + json.dumps(summary), flush=True)


def _dump(out_dir, res, H, Mh):
    if H is not None:
        res["heights"][str(Mh)] = H
    path = os.path.join(out_dir, "finite_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    main()
