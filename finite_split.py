#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 12s of newton-tall-bodies (PREREG-FINITE-SPLIT.md): the finite-height floor of arm 12 (FINITE-BOUND.md,
finite_bound.py) with the node-split correction of Lemma 7 (PREREG-COUPLED-SPLIT.md) carried over as Lemma F7.

Lemma F3 of FINITE-BOUND.md charges each cell [t_i, t_(i+1)] below the top with Delta Psi(x0 / Delta),
x0 = max(0, a_(j-1) - a_k), although the true drop is x = e_i + x0 + f_(i+1), e_i = A(t_i) - a_(j-1) >= 0,
f_(i+1) = a_k - A(t_(i+1)) >= 0; the cell that holds the top is charged Delta Psi(a_(j-1) / Delta) although the
chain of Lemma F3 gives Delta Psi(A(t_i) / Delta) with A(t_i) = a_(j-1) + e_i. Psi(t, a, .) is convex (Lemma F2),
so its tangent line at the charged rate lies below it: every cell earns s * (its e + its f), s = Psi'(charged rate)
>= 0. At an interior node t_n with area index j_n >= 1 the two pieces satisfy f_n + e_n = a_(j_n) - a_(j_n - 1)
>= hc, so the node earns at least hc min(s_(n-1), s_n). One bit per node says which neighbouring cell takes it;
`dp_split` minimises over index paths, the top cell and the bits. With split=False it is exactly finite_bound.dp.

A band and a cap make the larger grids affordable without changing the value: a transition whose index drop d
exceeds B costs at least cap on its own (Psi >= G(U, w) >= w - U/2), and every value is reported as
min(value, cap); a run that reaches the cap fails its checks.

Usage: python finite_split.py OUT_DIR A|B|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/finite_split_results.json after every run.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

import coupled_bound as cb
import finite_bound as fb

PI = math.pi
SAFETY = fb.SAFETY                     # reported bound = min(value, cap) * (1 - 1e-9)
CAP_MARGIN = 0.1                       # cap = upper reference of the height + 0.1
HEIGHTS = [0.7, 1.0, 1.5, 3.0]
PUBLISHED_FILE = os.path.join("results12", "finite_results.json")

# (height, perimeter bound, N, Mg, coupling, split), in run order
PLANS = {
    "A": ([(1.0, "bogosel", 100, 8000, True, False)]                       # X1: reproduction of arm 12
          + [(Mh, kind, 100, 8000, cpl, True) for Mh in HEIGHTS
             for kind, cpl in (("disk", False), ("elem", True), ("bogosel", True))]),
    "B": [(Mh, "bogosel", 200, 16000, True, True) for Mh in HEIGHTS],
    "quick": [(1.0, "bogosel", 10, 800, True, False), (1.0, "disk", 10, 800, False, True),
              (1.0, "bogosel", 10, 800, True, True), (3.0, "elem", 10, 800, True, True)],
}


# ---------------------------------------------------------------------------------------------
# the slope of Psi in w
# ---------------------------------------------------------------------------------------------
def phi_prime(x):
    """Derivative of the convex envelope phi: (x^4 + 3 x^2) / (1 + x^2)^2 on [0, 1], then 1 (phi is C^1)."""
    x = np.asarray(x, dtype=float)
    xc = np.minimum(x, 1.0)
    q = 1.0 + xc * xc
    return np.where(x <= 1.0, (xc ** 4 + 3.0 * xc * xc) / (q * q), 1.0)


def psi_and_slope(t, a, w, U, coupling=True):
    """(Psi, a subgradient of Psi in w) at (t, a, w) with perimeter bound U.

    Psi is computed exactly as finite_bound.psi computes it. Branch 1, G(U, w) = U phi(w/U), has slope
    phi'(w/U). Branch 2, G(L, w) with L = t w + 2a, has slope t phi(x) + phi'(x) (1 - t x), x = w / L (chain
    rule; 1 - t x = 2a / L >= 0). The slope of the larger branch is returned; at an exact tie both are
    subgradients. At w = 0 the slope is 0 (the right derivative; phi'(0) = phi(0) = 0)."""
    w = np.asarray(w, dtype=float)
    a = np.asarray(a, dtype=float)
    U = np.asarray(U, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        g1 = fb.G(U, w)
        Us = np.where(U > 0.0, U, 1.0)
        s1 = np.where(U > 0.0, phi_prime(w / Us), 1.0)
        if not coupling:
            val, s = g1, s1
        else:
            L = t * w + 2.0 * a
            g2 = fb.G(L, w)
            val = np.maximum(g1, g2)
            Ls = np.where(L > 0.0, L, 1.0)
            x = np.where(L > 0.0, w / Ls, 0.0)
            s2 = np.where(L > 0.0, t * fb.phi_env(x) + phi_prime(x) * (1.0 - t * x), 1.0)
            s = np.where(g2 > g1, s2, s1)
    s = np.where(w > 0.0, s, 0.0)
    return val, s


def psi_slope(t, a, w, U, coupling=True):
    return psi_and_slope(t, a, w, U, coupling)[1]


def slope_one(t, a, w, U, coupling=True) -> float:
    """The same subgradient for one point (used by the path recomputation, so both pick the same branch)."""
    return float(psi_slope(t, np.array([a]), np.array([w]), np.array([U]), coupling)[0])


# ---------------------------------------------------------------------------------------------
def min_spacing(a) -> float:
    """A lower bound for every a_j - a_(j-1), j = 1..Mg, of the float grid (np.diff is exact here: a_1 - a_0 = a_1,
    and for j >= 2 the two doubles are within a factor 2 of each other, Sterbenz), nudged down by 1e-12."""
    g = np.diff(np.asarray(a, dtype=float))
    return float(np.min(g)) * (1.0 - 1e-12)


def band_width(dt: float, hmin: float, Umax: float, Mg: int, cap: float) -> int:
    """B such that every transition with index drop d > B costs at least cap on its own.

    The charged drop is a_(j-1) - a_k >= (d - 1) hmin and the charge is >= Delta G(U_j, w) >= drop - Delta U_j / 2,
    because phi(x) >= x - 1/2 for every x >= 0 (on [0, 1] the difference is (x - 1)^2 / (2 (1 + x^2)))."""
    need = (cap + dt * Umax / 2.0) / hmin
    return min(Mg, int(math.ceil(need)) + 2)


def upper_reference(Mh: float) -> float:
    rad = fb.newton_radial(Mh)
    return min(fb.BEST_KNOWN.get(Mh, math.inf), rad["F"], PI / (1 + Mh * Mh))


def dp_split(Mh, N, Mg, U, coupling=True, split=True, cap=None, band=True, keep_path=False):
    """Minimum over top cells, nonincreasing index paths and node bits of Lemma F7's charge.

    State (k, b) at node n: k = area index of A(t_n), b = 1 if node n's spacing is credited to the NEXT cell
    (through e_n), b = 0 if to the PREVIOUS cell (through f_n). Node 0 has b = 0 and no credit. A cell from
    (j, b) to (k, b') costs c + s hs[j] [b = 1] + s hs[k] [b' = 0], with c the arm 12 charge, s the subgradient
    at the charged rate and hs[k] = hc for k >= 1, 0 for k = 0 (A(t_n) = 0 has no spacing). The top cell from
    (j, b) costs term + s_top hs[j] [b = 1]. split=False sets hc = 0: finite_bound.dp exactly."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(Mg)")
    t = fb.height_grid(Mh, N)
    hmin = min_spacing(a)
    hc = hmin if split else 0.0
    hs = np.full(Mg + 1, hc)
    hs[0] = 0.0
    capv = math.inf if cap is None else float(cap)
    Umax = float(np.max(U))
    V0 = np.full(Mg + 1, np.inf)
    V1 = np.full(Mg + 1, np.inf)
    V0[Mg] = 0.0                                 # A(0) = pi lies in (a[Mg-1], a[Mg]]
    best, best_at = math.inf, None
    bands = []
    if keep_path:
        ch0 = np.zeros((max(N - 1, 1), Mg + 1), dtype=np.int32)
        ch1 = np.zeros((max(N - 1, 1), Mg + 1), dtype=np.int32)
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt = t1 - t0
        term, sterm = psi_and_slope(t1, a, am1 / dt, U, coupling)
        term = dt * term                                      # = finite_bound's top charge, same arithmetic
        via1 = V1 + sterm * hs
        cand = np.minimum(V0, via1) + term
        k = int(np.argmin(cand))
        if cand[k] < best:
            best, best_at = float(cand[k]), (i, k, int(via1[k] < V0[k]))
        if i == N - 1:
            break
        B = band_width(dt, hmin, Umax, Mg, capv) if (band and cap is not None) else Mg
        bands.append(B)
        best0 = np.full(Mg + 1, np.inf)
        best1 = np.full(Mg + 1, np.inf)
        if keep_path:
            arg0 = ch0[i]
            arg1 = ch1[i]
        for d in range(0, B + 1):                # source j = k + d
            n = Mg + 1 - d
            aj, ajm1, Uj = a[d:], am1[d:], U[d:]
            ak = a[:n]
            drop = np.maximum(0.0, ajm1 - ak)
            val, sl = psi_and_slope(t1, aj, drop / dt, Uj, coupling)
            cost = dt * val                      # = finite_bound's edge charge, same arithmetic
            alt = V1[d:] + sl * hs[d:]
            v0s = V0[d:]
            W = np.minimum(v0s, alt) + cost      # target bit 1: the next cell takes node i+1's spacing
            W0 = W + sl * hs[:n]                 # target bit 0: this cell takes it
            b1 = best1[:n]
            b0 = best0[:n]
            if keep_path:
                code = 2 * d + (alt < v0s).astype(np.int32)
                u1 = W < b1
                b1[u1] = W[u1]
                av1 = arg1[:n]
                av1[u1] = code[u1]
                u0 = W0 < b0
                b0[u0] = W0[u0]
                av0 = arg0[:n]
                av0[u0] = code[u0]
            else:
                np.minimum(b1, W, out=b1)
                np.minimum(b0, W0, out=b0)
        V0 = np.minimum(best0, capv)
        V1 = np.minimum(best1, capv)
    value = min(best, capv)
    out = {"Mh": Mh, "N": N, "Mg": Mg, "coupling": coupling, "split": split, "cap": capv, "hc": hc,
           "dp_value": value, "bound_lo": value * (1.0 - SAFETY), "hit_cap": bool(best >= capv),
           "max_band": int(max(bands)) if bands else 0, "top_cell": best_at[0] if best_at else None}
    if keep_path and best_at is not None:
        i_top, k, b = best_at
        path, bits = [k], [b]
        for nidx in range(i_top, 0, -1):
            code = int((ch1 if b == 1 else ch0)[nidx - 1][k])
            k, b = k + (code >> 1), code & 1
            path.append(k)
            bits.append(b)
        path.reverse()
        bits.reverse()
        out["path_idx"] = path
        out["bits"] = bits
    return out


def recompute_split(Mh, N, Mg, U, path, bits, coupling=True, split=True):
    """Charge of (index path to the top cell, bits): costs with finite_bound's scalar functions, slopes with
    slope_one. The top cell is the cell that starts at the last node of the path."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    t = fb.height_grid(Mh, N)
    hc = min_spacing(a) if split else 0.0
    i_top = len(path) - 1
    costs, slopes = [], []
    monotone = True
    for i in range(i_top):
        j, k = path[i], path[i + 1]
        if k > j:
            monotone = False
        t1 = float(t[i + 1])
        dt = t1 - float(t[i])
        costs.append(fb.edge_cost_scalar(dt, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling))
        slopes.append(slope_one(t1, float(a[j]), max(0.0, float(am1[j]) - float(a[k])) / dt, float(U[j]),
                                coupling))
    j = path[i_top]
    t1 = float(t[i_top + 1])
    dt = t1 - float(t[i_top])
    costs.append(fb.term_cost_scalar(dt, t1, float(a[j]), float(am1[j]), float(U[j]), coupling))
    slopes.append(slope_one(t1, float(a[j]), float(am1[j]) / dt, float(U[j]), coupling))
    credit = 0.0
    for nidx in range(1, i_top + 1):
        h = hc if path[nidx] >= 1 else 0.0
        credit += h * (slopes[nidx] if bits[nidx] == 1 else slopes[nidx - 1])
    return {"cost": sum(costs) + credit, "plain": sum(costs), "credit": credit, "monotone": monotone,
            "starts_at_top": path[0] == Mg, "bit0_ok": bits[0] == 0, "top_cell": i_top}


def profile_costs(Mh, N, Mg, U, A_nodes, coupling=True):
    """For area values A_nodes[n] = A(t_n), n = 0..N-1, of a profile whose top lies in the last cell:

    plain  = arm 12's charge of its index path (Lemma F3),
    split  = Lemma F7's charge with the best bits: plain + sum_n hs min(s_(n-1), s_n),
    jensen = the same cells charged at the TRUE drops (the quantity both lemmas bound from below);
    the top cell's true drop is A(t_(N-1)) (Lemma F3, step 3). Lemma F7: plain <= split <= jensen."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    t = fb.height_grid(Mh, N)
    hc = min_spacing(a)
    A = [min(float(x), PI) for x in A_nodes]
    idx = [int(np.searchsorted(a, x, side="left")) for x in A]
    plain, jensen, slopes, monotone = 0.0, 0.0, [], True
    for i in range(N):
        j = idx[i]
        t1 = float(t[i + 1])
        dt = t1 - float(t[i])
        if i < N - 1:
            k = idx[i + 1]
            if k > j or A[i + 1] > A[i]:
                monotone = False
            x0 = max(0.0, float(am1[j]) - float(a[k]))
            plain += fb.edge_cost_scalar(dt, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
            xtrue = A[i] - A[i + 1]
        else:
            x0 = float(am1[j])
            plain += fb.term_cost_scalar(dt, t1, float(a[j]), float(am1[j]), float(U[j]), coupling)
            xtrue = A[i]
        slopes.append(slope_one(t1, float(a[j]), x0 / dt, float(U[j]), coupling))
        jensen += dt * fb.psi_scalar(t1, float(a[j]), xtrue / dt, float(U[j]), coupling)
    credit = sum((hc if idx[n] >= 1 else 0.0) * min(slopes[n - 1], slopes[n]) for n in range(1, N))
    return {"plain": plain, "split": plain + credit, "jensen": jensen, "monotone": monotone,
            "start_index": idx[0]}


def known_bodies(Mh):
    rad = fb.newton_radial(Mh)
    return (("radial", fb.radial_area_fn(rad), rad["F"]), ("cone", fb.cone_area_fn(Mh), PI / (1 + Mh * Mh)))


def published_dp(Mh, kind, N, Mg, coupling):
    """dp_value of arm 12's run from results12/finite_results.json (None if absent)."""
    try:
        with open(PUBLISHED_FILE) as fh:
            res = json.load(fh)
        for r in res["heights"][str(Mh)]["runs"]:
            if r["U"] == kind and r["N"] == N and r["Mg"] == Mg and bool(r["coupling"]) == bool(coupling):
                return float(r["dp_value"])
    except (OSError, KeyError, ValueError, TypeError):
        return None
    return None


def run_key(Mh, kind, N, Mg, coupling, split):
    return "M%s_%s_%d_%d%s%s" % (Mh, kind, N, Mg, "" if coupling else "_unc", "" if split else "_plain")


def run_one(Mh, kind, N, Mg, coupling, split, ucache):
    a = cb.area_grid(Mg)
    if (kind, Mg) not in ucache:
        ucache[(kind, Mg)] = np.asarray(fb.U_KINDS[kind](a), dtype=float)
    U = ucache[(kind, Mg)]
    rad = fb.newton_radial(Mh)
    upper = upper_reference(Mh)
    cap = (rad["F"] if kind == "disk" else upper) + CAP_MARGIN
    t0 = time.time()
    r = dp_split(Mh, N, Mg, U, coupling, split, cap=cap, band=True, keep_path=True)
    seconds = time.time() - t0
    value = r["dp_value"]
    path = r.pop("path_idx")
    bits = r.pop("bits")
    rec = recompute_split(Mh, N, Mg, U, path, bits, coupling, split)
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    t = fb.height_grid(Mh, N)
    known = {}
    for name, prof, truth in known_bodies(Mh):
        pc = profile_costs(Mh, N, Mg, U, [prof(float(x)) for x in t[:N]], coupling)
        pc["true_F"] = truth
        known[name] = pc
    checks = {
        "path_recomputed_matches": bool(rel <= 1e-12),
        "path_ok": bool(rec["monotone"] and rec["starts_at_top"] and rec["bit0_ok"]),
        "known_paths_monotone": all(v["monotone"] and v["start_index"] == Mg for v in known.values()),
        "known_plain_le_split_le_jensen_le_F": all(
            v["plain"] <= v["split"] + 1e-15 and v["split"] <= v["jensen"] * (1 + 1e-12) + 1e-15
            and v["jensen"] <= v["true_F"] + 1e-9 for v in known.values()),
        "below_known_paths": all(value <= (v["split"] if split else v["plain"]) + 1e-12 for v in known.values()),
        "no_cap": not r["hit_cap"],
    }
    if kind == "disk":
        checks["S1_disk_below_radial"] = bool(value <= rad["F"] + 1e-9)
    else:
        checks["below_upper_reference"] = bool(r["bound_lo"] <= upper)
    pub = published_dp(Mh, kind, N, Mg, coupling)
    if not split:
        checks["X1_reproduces_arm12"] = bool(pub is not None and abs(value - pub) <= 1e-12 * max(1.0, abs(pub)))
    elif pub is not None:
        checks["split_ge_arm12"] = bool(value >= pub - 1e-12)
    r.update({"U": kind, "key": run_key(Mh, kind, N, Mg, coupling, split), "seconds": round(seconds, 1),
              "radial_F": rad["F"], "upper_ref": upper, "published_plain_dp": pub,
              "path_recomputed": rec["cost"], "path_plain": rec["plain"], "path_credit": rec["credit"],
              "path_rel_diff": rel, "bits_to_next": int(sum(bits)), "known_paths": known, "checks": checks,
              "ok": all(checks.values()), "area_rounding_Nh": N * cb.A_TOP / Mg})
    stride = max(1, len(path) // 50)
    r["path_t"] = [float(t[i]) for i in range(0, len(path), stride)]
    r["path_a"] = [float(a[path[i]]) for i in range(0, len(path), stride)]
    return r


def summarise(res, plan):
    runs = res["runs"]
    reasons = ["%s: %s" % (r["key"], ",".join(k for k, v in r["checks"].items() if not v))
               for r in runs if not r["ok"]]
    x1 = [r["checks"]["X1_reproduces_arm12"] for r in runs if "X1_reproduces_arm12" in r["checks"]]
    s1 = [r["checks"]["S1_disk_below_radial"] for r in runs if "S1_disk_below_radial" in r["checks"]]
    per = {}
    for r in runs:
        if not r["split"]:
            continue
        h = per.setdefault(str(r["Mh"]), {"upper_ref": r["upper_ref"], "radial_F": r["radial_F"]})
        tag = r["U"] + ("" if r["coupling"] else "_unc") + "_%d_%d" % (r["N"], r["Mg"])
        h[tag] = r["bound_lo"] if r["ok"] else None
        h[tag + "_ok"] = r["ok"]
        if r["published_plain_dp"] is not None:
            h[tag + "_gain_over_arm12"] = r["dp_value"] - r["published_plain_dp"]
        if r["U"] == "bogosel" and r["coupling"] and r["ok"]:
            h["ratio_bogosel_to_upper_%d_%d" % (r["N"], r["Mg"])] = r["bound_lo"] / r["upper_ref"]

    def get(Mh, tag):
        return per.get(str(Mh), {}).get(tag)

    out = {"plan": plan, "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
           "X1": all(x1) if x1 else None, "S1": all(s1) if s1 else None, "per_height": per}
    if plan == "A":
        g1 = get(1.0, "bogosel_100_8000")
        gains = [get(Mh, "bogosel_100_8000_gain_over_arm12") for Mh in HEIGHTS]
        dsk = [(get(Mh, "disk_unc_100_8000"), get(Mh, "radial_F")) for Mh in (0.7, 1.0, 1.5)]
        out.update({
            "PS1_bogosel_M1_ge_0.915": None if g1 is None else g1 >= 0.915,
            "PS2_gain_positive_all_and_M0.7_gt_M3": None if any(g is None for g in gains) else
            (all(g > 0 for g in gains) and gains[0] > gains[3]),
            "PS3_disk_ge_0.97_radial_M0.7_1_1.5": None if any(d is None for d, _ in dsk) else
            all(d >= 0.97 * f for d, f in dsk),
        })
    if plan == "B":
        out["PS4_note"] = "PS4 and PS5 compare with plan A and are graded by hand (PREREG-FINITE-SPLIT.md)"
    return out


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: finite_split.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 12s, pre-registered in PREREG-FINITE-SPLIT.md",
           "theorem": "FINITE-BOUND.md Theorem F1 and Lemmas F2-F3; Lemma F7 of PREREG-FINITE-SPLIT.md",
           "constants": {"SAFETY": SAFETY, "CAP_MARGIN": CAP_MARGIN, "A_PAD": fb.A_PAD, "UP": cb.UP},
           "plan": plan, "runs": []}
    ucache = {}
    for Mh, kind, N, Mg, cpl, split in PLANS[plan]:
        r = run_one(Mh, kind, N, Mg, cpl, split, ucache)
        res["runs"].append(r)
        print("RUN", r["key"], "bound_lo=%.9f" % r["bound_lo"], "dp=%.15f" % r["dp_value"], "ok=%s" % r["ok"],
              "band=%d" % r["max_band"], "top_cell=%s" % r["top_cell"], "bits1=%d" % r["bits_to_next"],
              "credit=%.9f" % r["path_credit"], "s=%.1f" % r["seconds"], flush=True)
        kp = r["known_paths"]
        print("CHECK", r["key"], json.dumps(r["checks"]), "rel=%.2e" % r["path_rel_diff"],
              " ".join("%s=%.9f/%.9f/%.9f/%.9f" % (nm, kp[nm]["plain"], kp[nm]["split"], kp[nm]["jensen"],
                                                   kp[nm]["true_F"]) for nm in kp), flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "finite_split_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
