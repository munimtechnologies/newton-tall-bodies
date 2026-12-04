#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 12w of newton-tall-bodies (PREREG-FLOOR-VERIFY-FINITE.md): the finite-height floors of arm 12s
(Lemma F7 of PREREG-FINITE-SPLIT.md, graded in GRADE-FINITE-SPLIT.md) re-evaluated with directed rounding by a
second, separately written programme.

The theorem is unchanged (FINITE-BOUND.md Theorem F1, Lemmas F2-F3; Lemma F7). The floors 1.3969 / 0.9310 /
0.5137 / 0.1512 (Bogosel) and 1.3561 / 0.9078 / 0.5016 / 0.1478 (elementary) at M = 0.7 / 1 / 1.5 / 3 were computed
by `finite_split.dp_split` in round-to-nearest double precision with a relative safety factor of 1e-9. This file
computes the same finite minimum (over top cells, index paths and node bits) so that every floating-point step
errs on the low side, and reports it with no safety factor.

The cell charge. With x = a_(j-1) - a_k (the charged drop; x = a_(j-1) for the cell that holds the top) and
dt = t1 - t0, finite_split charges dt * Psi(t1, a_j, x / dt, U_j). Since G(L, w) = L phi(w / L) is positively
homogeneous,

    dt * Psi = max( G(U_j dt, x), G(t1 x + 2 a_j dt, x) ),
    G(L, x) = x^3 / (L^2 + x^2)  if x <= L,   x - L / 2  if x >= L.

G is nondecreasing in x and nonincreasing in L (d/dL [L phi(x/L)] = phi(y) - y phi'(y) <= 0), and
x -> G(t1 x + c, x) is nondecreasing (its derivative t1 phi(y) + phi'(y)(1 - t1 y) is >= 0 because
1 - t1 y = c / L >= 0). So `charge_lo` evaluates G at x rounded down and L rounded up, with each formula rounded
down. dt is rounded up (both arguments L grow with dt).

The node credit. Lemma F7 credits a node with hc times a slope s of the convex cell charge c(x) at the charged drop
x0; the tangent inequality c(x) >= c(x0) + s (x - x0) for x >= x0 holds for every s in [0, c'_+(x0)]. If branch
g = G(L_b(x), x) attains the max at x0 then c >= g with equality at x0, so c'_+(x0) >= g'(x0). `slope_lo` decides
the active branch with bracketed L values (U dt <= t1 x0 + 2 a dt means branch 1, because G decreases in L) and
takes the smaller lower bound of the two branch derivatives where the brackets overlap. The branch derivatives
phi'(x / (U dt)) and t1 phi(y) + phi'(y)(1 - t1 y), y = x / (t1 x + 2 a dt), are nondecreasing in their argument
(phi is convex and C^1; the second has derivative phi''(y)(1 - t1 y) >= 0), so they are evaluated at the argument
rounded down, each piece rounded down.

Everything else: hc is below every spacing of the area grid (exact differences, a relative 1e-12 off); sums along
paths are rounded down; the band is derived again with every quantity rounded up (a transition with index drop
d > B has drop >= (d - 1) hmin and charge >= G(U dt, x) >= x - U dt / 2 >= cap; credits are >= 0); values are
clipped at the cap after every step; no state is skipped.

Usage: python floor_verify_finite.py OUT_DIR E|B1|B2|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/floor_verify_finite_results.json after every run.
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
import finite_split as fs

PI = math.pi
CAP_MARGIN = fs.CAP_MARGIN


def dn(x):
    """The next double towards -inf (a lower bound for the exact result of one correctly rounded operation)."""
    return np.nextafter(x, -np.inf)


def up(x):
    """The next double towards +inf."""
    return np.nextafter(x, np.inf)


# dp values (before the 1e-9 safety factor) printed by arm 12s (results12s/plan-A and plan-B stdout.txt)
PUBLISHED_DP = {
    (0.7, "bogosel", 200, 16000, True, True): 1.396976267205724,
    (1.0, "bogosel", 200, 16000, True, True): 0.931099708276835,
    (1.5, "bogosel", 200, 16000, True, True): 0.513751594363893,
    (3.0, "bogosel", 200, 16000, True, True): 0.151283310872401,
    (0.7, "elem", 100, 8000, True, True): 1.356193753169214,
    (1.0, "elem", 100, 8000, True, True): 0.907816361291293,
    (1.5, "elem", 100, 8000, True, True): 0.501620201424159,
    (3.0, "elem", 100, 8000, True, True): 0.147826275989763,
    (1.0, "disk", 100, 8000, False, True): 1.171006791575747,
    (1.0, "bogosel", 100, 8000, True, False): 0.907066585082190,
}
# the published floors, rounded down to 4 decimals (GRADE-FINITE-SPLIT.md, "Claim")
PUBLISHED_FLOOR = {
    ("bogosel", 0.7): 1.3969, ("bogosel", 1.0): 0.9310, ("bogosel", 1.5): 0.5137, ("bogosel", 3.0): 0.1512,
    ("elem", 0.7): 1.3561, ("elem", 1.0): 0.9078, ("elem", 1.5): 0.5016, ("elem", 3.0): 0.1478,
}

# (height, perimeter bound, N, Mg, coupling, split), in run order
PLANS = {
    "E": [(1.0, "disk", 100, 8000, False, True),        # S1: the disk relaxation must stay below Newton's radial value
          (1.0, "bogosel", 100, 8000, True, False),     # X1: the uncorrected programme of arm 12
          (0.7, "elem", 100, 8000, True, True), (1.0, "elem", 100, 8000, True, True),
          (1.5, "elem", 100, 8000, True, True), (3.0, "elem", 100, 8000, True, True)],
    "B1": [(0.7, "bogosel", 200, 16000, True, True), (1.0, "bogosel", 200, 16000, True, True)],
    "B2": [(1.5, "bogosel", 200, 16000, True, True), (3.0, "bogosel", 200, 16000, True, True)],
    "quick": [(1.0, "disk", 10, 800, False, True), (1.0, "bogosel", 10, 800, True, False),
              (1.0, "bogosel", 10, 800, True, True), (3.0, "elem", 10, 800, True, True)],
}


# ---------------------------------------------------------------------------------------------
# directed pieces
# ---------------------------------------------------------------------------------------------
def G_lo(L, x):
    """A lower bound for G(L, x) at the given doubles (L >= 0, x >= 0); 0 where x <= 0, x where L <= 0."""
    L = np.asarray(L, dtype=float)
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        num = dn(dn(x * x) * x)
        den = up(up(L * L) + up(x * x))
        small = dn(num / den)                       # x <= L: x^3 / (L^2 + x^2)
        big = dn(x - 0.5 * L)                       # x >= L: x - L/2 (L/2 is exact)
        val = np.where(x <= L, small, big)
        val = np.where(L > 0.0, val, x)
    val = np.where(x > 0.0, val, 0.0)
    return np.maximum(val, 0.0)


def phi_lo(y):
    """A lower bound for phi(y) = y^3 / (1 + y^2) (y <= 1), y - 1/2 (y >= 1), at the double y >= 0."""
    y = np.asarray(y, dtype=float)
    yc = np.minimum(y, 1.0)
    small = dn(dn(dn(yc * yc) * yc) / up(1.0 + up(yc * yc)))
    big = dn(y - 0.5)
    return np.maximum(np.where(y <= 1.0, small, big), 0.0)


def dphi_lo(y):
    """A lower bound for phi'(y) = (y^4 + 3 y^2) / (1 + y^2)^2 (y <= 1), 1 (y >= 1), at the double y >= 0."""
    y = np.asarray(y, dtype=float)
    yc = np.minimum(y, 1.0)
    y2 = dn(yc * yc)
    num = dn(y2 * dn(y2 + 3.0))
    q = up(1.0 + up(yc * yc))
    small = dn(num / up(q * q))
    return np.maximum(np.where(y < 1.0, small, 1.0), 0.0)


def lengths(x_lo, aj, Uj, t1, dt_up, coupling):
    """Upper bounds L1 >= U dt and L2 >= t1 x + 2 a dt at x = x_lo."""
    L1 = up(np.asarray(Uj, dtype=float) * dt_up)
    if not coupling:
        return L1, None
    L2 = up(up(t1 * x_lo) + up((2.0 * np.asarray(aj, dtype=float)) * dt_up))
    return L1, L2


def charge_lo_x(x_lo, aj, Uj, t1, dt_up, coupling=True):
    """A lower bound for the cell charge max(G(U dt, x), G(t1 x + 2 a dt, x)) for every x >= x_lo, dt <= dt_up."""
    x_lo = np.maximum(np.asarray(x_lo, dtype=float), 0.0)
    L1, L2 = lengths(x_lo, aj, Uj, t1, dt_up, coupling)
    g = G_lo(L1, x_lo)
    if coupling:
        g = np.maximum(g, G_lo(L2, x_lo))
    return g


def slope_lo_x(x_lo, x_hi, aj, Uj, t1, dt_lo, dt_up, coupling=True):
    """A number in [0, c'_+(x0)] for every x0 in [x_lo, x_hi] and dt in [dt_lo, dt_up]: the right derivative in x
    of the cell charge c at the charged drop. Zero where x_hi <= 0."""
    x_lo = np.maximum(np.asarray(x_lo, dtype=float), 0.0)
    x_hi = np.asarray(x_hi, dtype=float)
    Uj = np.asarray(Uj, dtype=float)
    L1_up, L2_up = lengths(x_lo, aj, Uj, t1, dt_up, coupling)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        y1 = np.where(L1_up > 0.0, dn(x_lo / L1_up), np.inf)
        s1 = dphi_lo(np.where(np.isfinite(y1), y1, 1.0))
        if coupling:
            aj = np.asarray(aj, dtype=float)
            y2 = np.where(L2_up > 0.0, dn(x_lo / L2_up), 0.0)
            one_minus = np.maximum(dn(1.0 - up(t1 * y2)), 0.0)
            s2 = np.maximum(dn(dn(t1 * phi_lo(y2)) + dn(dphi_lo(y2) * one_minus)), 0.0)
            # branch decision at the true x0 and dt: branch 1 is active when U dt <= t1 x0 + 2 a dt
            L1_lo = dn(Uj * dt_lo)
            L2_lo = dn(dn(t1 * x_lo) + dn((2.0 * aj) * dt_lo))
            L2_hi = up(up(t1 * x_hi) + up((2.0 * aj) * dt_up))
            s = np.where(L1_up <= L2_lo, s1, np.where(L1_lo > L2_hi, s2, np.minimum(s1, s2)))
        else:
            s = s1
    s = np.where(x_hi > 0.0, s, 0.0)
    return np.maximum(s, 0.0)


def hc_of(a) -> float:
    """A number below every spacing a_j - a_(j-1) of the float area grid (exact differences, minus 1e-12 relative)."""
    g = np.diff(np.asarray(a, dtype=float))
    return float(np.min(g)) * (1.0 - 1e-12)


def band_f(dt_up: float, hmin_lo: float, umax: float, cap: float, Mg: int) -> int:
    """B such that every transition with index drop d > B has exact charge >= cap (FINITE: G(U dt, x) >= x - U dt/2)."""
    need = float(up(up(cap + 0.5 * float(up(dt_up * umax))) / hmin_lo))
    return min(Mg, int(math.ceil(need)) + 2)


def dn_sum(x, y):
    """x + y rounded down where the sum is finite; an infinite (unreachable) sum stays infinite."""
    s = x + y
    return np.where(np.isfinite(s), dn(s), s)


# ---------------------------------------------------------------------------------------------
# the dynamic programme
# ---------------------------------------------------------------------------------------------
def dp_verify_finite(Mh, N, Mg, U, coupling=True, split=True, cap=None, keep_path=True):
    """Lower bound (directed rounding) for the minimum over top cells, nonincreasing index paths and node bits of
    Lemma F7's charge. State (k, b) at node n as in finite_split.dp_split (b = 1: node n's spacing is credited to
    the NEXT cell). split=False sets hc = 0 (Lemma F3 alone, finite_bound.dp)."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(Mg)")
    t = fb.height_grid(Mh, N)
    hc = hc_of(a) if split else 0.0
    hmin_lo = float(dn(np.min(np.diff(a))))
    umax = float(np.max(U))
    capv = math.inf if cap is None else float(cap)
    has_sp = np.arange(Mg + 1) >= 1                 # A = 0 (index 0) has no spacing
    V0 = np.full(Mg + 1, np.inf)
    V1 = np.full(Mg + 1, np.inf)
    V0[Mg] = 0.0                                    # A(0) = pi lies in (a[Mg-1], a[Mg]]; node 0 has b = 0
    best, best_at = math.inf, None
    bands = []
    if keep_path:
        ch0 = np.zeros((max(N - 1, 1), Mg + 1), dtype=np.int32)
        ch1 = np.zeros((max(N - 1, 1), Mg + 1), dtype=np.int32)
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt_lo = float(dn(t1 - t0))
        dt_up = float(up(t1 - t0))
        # the cell that holds the top: charged drop a_(j-1), exact
        term = charge_lo_x(am1, a, U, t1, dt_up, coupling)
        s_top = slope_lo_x(am1, am1, a, U, t1, dt_lo, dt_up, coupling)
        cr_top = np.where(has_sp, np.maximum(dn(hc * s_top), 0.0), 0.0)
        via1 = dn_sum(V1, cr_top)
        cand = dn_sum(np.minimum(V0, via1), term)
        k = int(np.argmin(cand))
        if cand[k] < best:
            best, best_at = float(cand[k]), (i, k, int(via1[k] < V0[k]))
        if i == N - 1:
            break
        B = band_f(dt_up, hmin_lo, umax, capv, Mg) if math.isfinite(capv) else Mg
        bands.append(B)
        best0 = np.full(Mg + 1, np.inf)
        best1 = np.full(Mg + 1, np.inf)
        if keep_path:
            arg0 = ch0[i]
            arg1 = ch1[i]
        for d in range(B + 1):                      # source j = k + d
            n = Mg + 1 - d
            js = slice(d, Mg + 1)
            ks = slice(0, n)
            if d <= 1:                              # a_(j-1) - a_k <= 0: charge 0, slope 0
                v0s, v1s = V0[js], V1[js]
                src = v1s < v0s
                W = np.minimum(v0s, v1s)
                W0 = W
            else:
                x_lo = np.maximum(dn(am1[js] - a[ks]), 0.0)
                x_hi = up(am1[js] - a[ks])
                c = charge_lo_x(x_lo, a[js], U[js], t1, dt_up, coupling)
                s = slope_lo_x(x_lo, x_hi, a[js], U[js], t1, dt_lo, dt_up, coupling)
                cr = np.maximum(dn(hc * s), 0.0)    # j >= 2 always has a spacing
                v0s = V0[js]
                alt = dn_sum(V1[js], cr)            # source bit 1: this cell takes the source node's spacing
                src = alt < v0s
                W = dn_sum(np.minimum(v0s, alt), c)
                W0 = dn_sum(W, np.where(has_sp[ks], cr, 0.0))   # target bit 0: this cell takes the target's
            b1 = best1[ks]
            b0 = best0[ks]
            if keep_path:
                code = (2 * d + src.astype(np.int32)).astype(np.int32)
                u1 = W < b1
                b1[u1] = W[u1]
                av1 = arg1[ks]
                av1[u1] = code[u1]
                u0 = W0 < b0
                b0[u0] = W0[u0]
                av0 = arg0[ks]
                av0[u0] = code[u0]
            else:
                np.minimum(b1, W, out=b1)
                np.minimum(b0, W0, out=b0)
        V0 = np.minimum(best0, capv)
        V1 = np.minimum(best1, capv)
    value = min(best, capv)
    out = {"Mh": Mh, "N": N, "Mg": Mg, "coupling": coupling, "split": split, "cap": capv, "hc": hc,
           "value_directed": value, "hit_cap": bool(best >= capv),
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


# ---------------------------------------------------------------------------------------------
def floor4(v):
    """Round down to 4 decimals (never up)."""
    return math.floor(v * 10000.0) / 10000.0


def run_one(Mh, kind, N, Mg, coupling, split, ucache):
    a = cb.area_grid(Mg)
    if (kind, Mg) not in ucache:
        ucache[(kind, Mg)] = np.asarray(fb.U_KINDS[kind](a), dtype=float)
    U = ucache[(kind, Mg)]
    rad = fb.newton_radial(Mh)
    upper = fs.upper_reference(Mh)
    cap = (rad["F"] if kind == "disk" else upper) + CAP_MARGIN
    t0 = time.time()
    r = dp_verify_finite(Mh, N, Mg, U, coupling, split, cap=cap, keep_path=True)
    seconds = time.time() - t0
    value = r["value_directed"]
    path = r.pop("path_idx")
    bits = r.pop("bits")
    rec = fs.recompute_split(Mh, N, Mg, U, path, bits, coupling, split)     # round to nearest, scalar reference
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    t = fb.height_grid(Mh, N)
    known = {}
    for name, prof, truth in fs.known_bodies(Mh):
        pc = fs.profile_costs(Mh, N, Mg, U, [prof(float(x)) for x in t[:N]], coupling)
        pc["true_F"] = truth
        known[name] = pc
    key = (Mh, kind, N, Mg, coupling, split)
    pub = PUBLISHED_DP.get(key)
    rel_pub = None if pub is None else (value - pub) / pub
    checks = {
        "path_recomputed_close": bool(rel <= 1e-11),
        "value_not_above_path": bool(value <= rec["cost"] * (1.0 + 1e-12)),
        "path_ok": bool(rec["monotone"] and rec["starts_at_top"] and rec["bit0_ok"]),
        "known_paths_monotone": all(v["monotone"] and v["start_index"] == Mg for v in known.values()),
        "known_plain_le_split_le_jensen_le_F": all(
            v["plain"] <= v["split"] + 1e-15 and v["split"] <= v["jensen"] * (1 + 1e-12) + 1e-15
            and v["jensen"] <= v["true_F"] + 1e-9 for v in known.values()),
        "below_known_paths": all(value <= (v["split"] if split else v["plain"]) + 1e-12 for v in known.values()),
        "no_cap": not r["hit_cap"],
        "matches_published_dp": bool(pub is None or abs(value - pub) <= 1e-11 * abs(pub)),
    }
    if kind == "disk":
        checks["S1_disk_below_radial"] = bool(value <= rad["F"] + 1e-9)
    else:
        checks["below_upper_reference"] = bool(value <= upper)
    r.update({"U": kind, "key": fs.run_key(Mh, kind, N, Mg, coupling, split), "seconds": round(seconds, 1),
              "radial_F": rad["F"], "upper_ref": upper, "published_dp": pub, "published_signed_rel_diff": rel_pub,
              "path_recomputed": rec["cost"], "path_rel_diff": rel, "bits_to_next": int(sum(bits)),
              "known_paths": known, "checks": checks, "ok": all(checks.values())})
    return r


def summarise(res, plan):
    runs = res["runs"]
    reasons = ["%s: %s" % (r["key"], ",".join(k for k, v in r["checks"].items() if not v))
               for r in runs if not r["ok"]]
    vals = {r["key"]: r["value_directed"] for r in runs}
    confirms = {}
    for r in runs:
        fl = PUBLISHED_FLOOR.get((r["U"], r["Mh"]))
        if fl is not None and r["split"] and r["coupling"] and (r["N"], r["Mg"]) in ((200, 16000), (100, 8000)):
            if r["U"] == "bogosel" and (r["N"], r["Mg"]) != (200, 16000):
                continue
            confirms["%s_M%s" % (r["U"], r["Mh"])] = bool(r["ok"] and floor4(r["value_directed"]) >= fl)
    rels = [r["published_signed_rel_diff"] for r in runs if r["published_signed_rel_diff"] is not None]
    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "values_directed": vals,
        "floors_4dp": {r["key"]: floor4(r["value_directed"]) for r in runs if r["ok"] and r["U"] != "disk"},
        "confirms": confirms,
        "all_confirmed": (all(confirms.values()) if confirms else None),
        "max_abs_rel_diff_vs_published_dp": max(abs(x) for x in rels) if rels else None,
        "PF1_all_within_1e-12_of_published_dp": all(abs(x) <= 1e-12 for x in rels) if rels else None,
        "PF2_directed_below_published_in_every_run": all(x <= 0.0 for x in rels) if rels else None,
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: floor_verify_finite.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 12w, pre-registered in PREREG-FLOOR-VERIFY-FINITE.md",
           "theorem": "FINITE-BOUND.md Theorem F1 and Lemmas F2-F3; Lemma F7 of PREREG-FINITE-SPLIT.md (unchanged)",
           "constants": {"CAP_MARGIN": CAP_MARGIN, "A_PAD": fb.A_PAD, "UP": cb.UP},
           "plan": plan, "runs": []}
    ucache = {}
    for Mh, kind, N, Mg, cpl, split in PLANS[plan]:
        r = run_one(Mh, kind, N, Mg, cpl, split, ucache)
        res["runs"].append(r)
        print("RUN", r["key"], "value_directed=%.15f" % r["value_directed"], "ok=%s" % r["ok"],
              "band=%d" % r["max_band"], "top_cell=%s" % r["top_cell"], "bits1=%d" % r["bits_to_next"],
              "published_dp=%s" % r["published_dp"],
              "rel=%s" % (None if r["published_signed_rel_diff"] is None
                          else "%.2e" % r["published_signed_rel_diff"]),
              "s=%.1f" % r["seconds"], flush=True)
        kp = r["known_paths"]
        print("CHECK", r["key"], json.dumps(r["checks"]), "path_rel=%.2e" % r["path_rel_diff"],
              " ".join("%s=%.9f/%.9f/%.9f/%.9f" % (nm, kp[nm]["plain"], kp[nm]["split"], kp[nm]["jensen"],
                                                   kp[nm]["true_F"]) for nm in kp), flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "floor_verify_finite_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
