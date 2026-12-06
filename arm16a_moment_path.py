#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human expert has checked it.
"""Arm 16a (PREREG-ARM16A.md): can a polar-moment state lift the coupled floor on the floor's own optimal path?

The coupled two-dimensional programme (COUPLED-BOUND.md, arm 10c) attains its floor on one cheapest area path A*(t).
A programme with state (A, J0) (J0 = polar moment of the level set about the disk centre) and the level charge of
NOTE-ARM16-MOMENT-STATE.md (Lemma M4, with the perimeter cap of Lemma M3) can beat that floor by at most

    gain(A*) = min over admissible J0 paths of  sum_cells dt * G_cell(J0, a)  -  sum_cells dt * w^3 / Pc^2,

because its minimum is at most its charge on (A*, best J0 path). This script computes gain(A*) for the stored
cheapest paths of arm 10c (as arm 13p does for the inradius), with the same midpoint arithmetic as
arm13p_path.continuum_2d. Nothing here is a floor.

Cell m (t in [m/n, (m+1)/n]): w = (A(ta) - A(tb)) n, Am = (A(ta) + A(tb))/2, tm = midpoint,
Pc = min(U(Am), tm w + 2 Am) (the coupled cap, U = lemma_b.elementary_U), base = w^3 / Pc^2.
J0 path: node values J_k, J_0 = pi/2, A_k^2/(2 pi) <= J_k <= A_k - A_k^2/(2 pi) (Lemma M3, classical part),
a = (J_k - J_k+1) n in [0, w] (|x| <= 1, v >= 0). Cell charge with Jm = (J_k + J_k+1)/2:
    Pb = min(Pc, sqrt(192 Jm / Am))                                   (Lemma M3)
    infeasible if 4 Jm > Pb                                           (Lemma M1: 4 J0 <= P <= Pb)
    G = w^3/Pb^2 + 2 (w/Pb^2) (w u_lo - a)^2 / (u_lo (1 - u_lo)) if a/w < u_lo, else w^3/Pb^2,
    u_lo = max(4 Jm / Pb, 4 Am^2 / Pb^2)                              (Lemmas M1, M2, M4)
The adversary's best J0 path is found by a DP on the deviation from the centred-disk path, delta = J0 - A^2/(2 pi)
>= 0, on a grid; delta = 0 (the disk path of Lemma M5) is on every grid, so the DP is never worse than it.

Usage: python arm16a_moment_path.py OUT_DIR [quick]
"""
import json
import math
import os
import sys
import time

import numpy as np

import arm13p_path as P13
import lemma_b as L

PI = math.pi
C_COUPLE = 192.0
U_CLIP = 1.0 - 1e-15
GRIDS = [(100, 2001), (200, 4001), (400, 8001), (400, 16001)]   # (time cells n, delta grid points NJ)
QUICK_GRIDS = [(40, 401), (80, 801)]
NBINS = 10


# ------------------------------------------------------------------------------------------------ level charge
def cell_charge(w, A, Pc, J, a):
    """Lemma M4 charge per unit time on one cell, vectorised over J and a (broadcast). inf where infeasible."""
    J, a = np.broadcast_arrays(np.asarray(J, dtype=float), np.asarray(a, dtype=float))
    if w <= 0.0:
        return np.zeros(J.shape)
    if A > 0.0:
        Pb = np.minimum(Pc, np.sqrt(C_COUPLE * np.maximum(J, 0.0) / A))
    else:
        Pb = np.full(J.shape, float(Pc))
    Pb = np.maximum(Pb, 1e-300)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        hold = w ** 3 / Pb ** 2
        u_lo = np.minimum(np.maximum(4.0 * J / Pb, 4.0 * A * A / Pb ** 2), U_CLIP)
        gap = w * u_lo - a
        extra = np.where(gap > 0.0, 2.0 * w * gap * gap / (Pb ** 2 * u_lo * (1.0 - u_lo)), 0.0)
    out = hold + extra
    return np.where(4.0 * J > Pb * (1.0 + 1e-12), np.inf, out)


def cell_parts(w, A, Pc, J, a):
    """(Hoelder part gain from the M3 cap, moment part) for scalars; for the bin report."""
    if w <= 0.0:
        return 0.0, 0.0
    Pb = min(Pc, math.sqrt(C_COUPLE * max(J, 0.0) / A)) if A > 0.0 else Pc
    hold = w ** 3 / Pb ** 2 - w ** 3 / Pc ** 2
    tot = float(cell_charge(w, A, Pc, np.array([J]), np.array([a]))[0])
    return hold, tot - w ** 3 / Pb ** 2


# ------------------------------------------------------------------------------------------------ paths
def path_cells(A_fn, n, U=L.elementary_U):
    """Per-cell (tm, Am, w, Pc, base, A_a, A_b), same arithmetic as arm13p_path.continuum_2d."""
    cells = []
    for m in range(n):
        ta, tb = m / float(n), (m + 1) / float(n)
        Aa, Ab = A_fn(ta), A_fn(tb)
        w = (Aa - Ab) * n
        tm = 0.5 * (ta + tb)
        Am = 0.5 * (Aa + Ab)
        Pc = min(U(Am), tm * w + 2.0 * Am)
        base = w ** 3 / Pc ** 2 / n if w > 0.0 else 0.0
        cells.append((tm, Am, w, Pc, base, Aa, Ab))
    return cells


def baseline(cells):
    s = 0.0
    for c in cells:
        s += c[4]
    return s


def jdisk(A):
    return A * A / (2.0 * PI)


def disk_path_total(cells, n):
    """Charge of the centred-disk J0 path (J_k = A_k^2 / (2 pi)), exact node values (Lemma M5's adversary)."""
    s = 0.0
    for (tm, Am, w, Pc, base, Aa, Ab) in cells:
        if w <= 0.0:
            continue
        Ja, Jb = jdisk(Aa), jdisk(Ab)
        c = cell_charge(w, Am, Pc, np.array([0.5 * (Ja + Jb)]), np.array([(Ja - Jb) * n]))[0]
        s += float(c) / n
    return s


def adversary_dp(cells, n, NJ):
    """Least total charge over J0 paths J_k = A_k^2/(2 pi) + delta_k, delta_k on a grid of NJ points in [0, pi/4].

    Returns (total, delta path, relaxed node count). delta_0 = 0; node bound delta_k <= A_k - A_k^2/pi;
    a = a_disk + (delta_k - delta_k+1) n must lie in [0, w]."""
    dd = (PI / 4.0) / (NJ - 1)
    grid = dd * np.arange(NJ)
    V = np.full(NJ, np.inf)
    V[0] = 0.0
    back = []
    relaxed = 0
    for (tm, Am, w, Pc, base, Aa, Ab) in cells:
        Ja, Jb = jdisk(Aa), jdisk(Ab)
        a_disk = (Ja - Jb) * n
        new = np.full(NJ, np.inf)
        arg = np.zeros(NJ, dtype=np.int32)
        if w <= 0.0:
            new = V.copy()                     # no drop: a = 0, delta unchanged, no charge
        else:
            step = n * dd
            d_up = int(math.floor(max(a_disk, 0.0) / step + 1e-9))        # delta may rise (a < a_disk)
            d_dn = int(math.floor(max(w - a_disk, 0.0) / step + 1e-9))    # delta may fall (a > a_disk)
            jm_disk = 0.5 * (Ja + Jb)
            for d in range(-d_up, d_dn + 1):  # delta_{k+1} index q = p - d
                if d >= 0:
                    if d >= NJ:
                        continue
                    Vp = V[d:]
                    dq = grid[:NJ - d]
                    dp = grid[d:]
                    sl = slice(0, NJ - d)
                else:
                    e = -d
                    if e >= NJ:
                        continue
                    Vp = V[:NJ - e]
                    dq = grid[e:]
                    dp = grid[:NJ - e]
                    sl = slice(e, NJ)
                a = a_disk + d * dd * n
                c = Vp + cell_charge(w, Am, Pc, jm_disk + 0.5 * (dp + dq), a) / n
                sub = new[sl]
                better = c < sub
                sub[better] = c[better]
                arg[sl][better] = d
        cap = Ab - Ab * Ab / PI + 1e-12
        mask = grid <= cap
        if not np.any(mask & np.isfinite(new)):
            relaxed += 1
        new[~mask] = np.inf
        V = new
        back.append(arg)
    q = int(np.argmin(V))
    total = float(V[q])
    path = [q]
    for arg in reversed(back):
        q = q + int(arg[q])
        path.append(q)
    path.reverse()
    return total, [float(grid[i]) for i in path], relaxed


def path_report(cells, n, deltas):
    """Per-bin base, charge, Hoelder-cap part and moment part along a J0 path given by node deltas."""
    bins = [{"t_lo": b / float(NBINS), "t_hi": (b + 1) / float(NBINS), "base": 0.0, "charge": 0.0,
             "cap_part": 0.0, "moment_part": 0.0} for b in range(NBINS)]
    for m, (tm, Am, w, Pc, base, Aa, Ab) in enumerate(cells):
        b = min(int(tm * NBINS), NBINS - 1)
        Ja, Jb = jdisk(Aa) + deltas[m], jdisk(Ab) + deltas[m + 1]
        a = (Ja - Jb) * n
        Jm = 0.5 * (Ja + Jb)
        bins[b]["base"] += base
        if w > 0.0:
            c = float(cell_charge(w, Am, Pc, np.array([Jm]), np.array([a]))[0]) / n
            hp, mp = cell_parts(w, Am, Pc, Jm, a)
            bins[b]["charge"] += c
            bins[b]["cap_part"] += hp / n
            bins[b]["moment_part"] += mp / n
    return bins


def run_one(A_fn, n, NJ):
    t0 = time.time()
    cells = path_cells(A_fn, n)
    base = baseline(cells)
    disk = disk_path_total(cells, n)
    dp, deltas, relaxed = adversary_dp(cells, n, NJ)
    J_at = {}
    for k in range(0, n + 1, max(1, n // 10)):
        J_at["%.2f" % (k / float(n))] = jdisk(A_fn(k / float(n))) + deltas[k]
    return {"n": n, "NJ": NJ, "base": base, "disk": disk, "dp": dp, "gain_disk": disk - base, "gain_dp": dp - base,
            "gain_upper": min(disk, dp) - base, "relaxed_nodes": relaxed, "J0_path": J_at,
            "bins": path_report(cells, n, deltas), "seconds": round(time.time() - t0, 1)}


# ------------------------------------------------------------------------------------------------ main
def main(argv):
    if len(argv) < 2:
        print("usage: arm16a_moment_path.py OUT_DIR [quick]")
        return 2
    out_dir = argv[1]
    quick = len(argv) > 2 and argv[2] == "quick"
    os.makedirs(out_dir, exist_ok=True)
    paths = {"cone": P13.cone_A, "ceiling": P13.ceiling_A}
    info = {}
    for name, key in (("Aelem", P13.KEY_ELEM), ("Abog", P13.KEY_BOG)):
        ts, As, dpv = P13.load_path(key)
        paths[name] = P13.table_fn(ts, As)
        info[name] = {"key": key, "dp_value": dpv}
    grids = QUICK_GRIDS if quick else GRIDS
    res = {"study": "newton-tall-bodies arm 16a, pre-registered in PREREG-ARM16A.md", "c_couple": C_COUPLE,
           "grids": grids, "paths": info, "runs": {}}
    checks = {}
    for name in ("cone", "ceiling", "Aelem", "Abog"):
        for n, NJ in grids:
            r = run_one(paths[name], n, NJ)
            ref = P13.continuum_2d(paths[name], n)
            r["base_minus_continuum_2d"] = r["base"] - ref
            tag = "%s_n%d_NJ%d" % (name, n, NJ)
            res["runs"][tag] = r
            print("RUN %s base=%.9f disk=%.9f dp=%.9f gain_disk=%.9f gain_dp=%.9f gain_upper=%.9f relaxed=%d "
                  "base_check=%.1e seconds=%s" % (tag, r["base"], r["disk"], r["dp"], r["gain_disk"], r["gain_dp"],
                                                  r["gain_upper"], r["relaxed_nodes"], r["base_minus_continuum_2d"],
                                                  r["seconds"]))
            sys.stdout.flush()
            _dump(out_dir, res)
    fine = "n%d_NJ%d" % grids[-1]
    prev = "n%d_NJ%d" % grids[-2]
    R = res["runs"]
    for name in ("Aelem", "Abog"):
        r = R["%s_%s" % (name, fine)]
        print("PATH %s J0 path (fine): %s" % (name, " ".join("%s:%.5f" % kv for kv in sorted(r["J0_path"].items()))))
        for b in r["bins"]:
            print("BIN %s t=[%.1f,%.1f] base=%.6f charge=%.6f cap_part=%.6f moment_part=%.6f" % (
                name, b["t_lo"], b["t_hi"], b["base"], b["charge"], b["cap_part"], b["moment_part"]))
    checks["Q1_base_equals_continuum_2d_1e-12"] = all(abs(r["base_minus_continuum_2d"]) <= 1e-12 for r in R.values())
    checks["Q1_Aelem_read_right"] = info["Aelem"]["dp_value"] - 0.02 <= R["Aelem_" + fine]["base"] <= 1.50
    checks["Q2_cone_base_pi_1e-3"] = abs(R["cone_" + fine]["base"] - PI) <= 1e-3
    checks["Q3_cone_gain_dp_1e-6"] = abs(R["cone_" + fine]["gain_dp"]) <= 1e-6
    checks["Q4_gains_nonnegative_dp_le_disk"] = all(r["gain_dp"] >= -1e-12 and r["dp"] <= r["disk"] + 1e-12
                                                    for r in R.values())
    checks["Q5_no_relaxed_nodes"] = all(r["relaxed_nodes"] == 0 for r in R.values())
    if not quick:
        checks["Q6_finer_delta_grid_not_worse"] = all(
            R["%s_%s" % (nm, fine)]["dp"] <= R["%s_%s" % (nm, prev)]["dp"] + 1e-12
            for nm in ("cone", "ceiling", "Aelem", "Abog"))
    ok = all(checks.values())
    for k, v in checks.items():
        print("CHECK %s %s" % (k, "pass" if v else "FAIL"))
    g_bog = R["Abog_" + fine]["gain_upper"]
    g_elem = R["Aelem_" + fine]["gain_upper"]
    conv = abs(g_bog - R["Abog_n200_NJ4001"]["gain_upper"]) if "Abog_n200_NJ4001" in R else None
    g_star = max(g_bog, g_elem)
    outcome = "dead" if g_star < 0.01 else ("alive" if g_star >= 0.03 else "unclear")
    summary = {"checks_all_pass": ok, "G_star": g_star, "gain_upper_Abog": g_bog, "gain_upper_Aelem": g_elem,
               "gain_disk_Abog": R["Abog_" + fine]["gain_disk"], "gain_dp_Abog": R["Abog_" + fine]["gain_dp"],
               "abog_convergence_200_vs_fine": conv, "outcome": outcome if ok else "gates-failed"}
    bins = R["Abog_" + fine]["bins"]
    extra = [b["charge"] - b["base"] for b in bins]
    tot = sum(extra)
    summary["share_of_Abog_gain_from_t_ge_0_8"] = (sum(extra[8:]) / tot) if tot > 1e-12 else None
    res["checks"] = checks
    res["summary"] = summary
    _dump(out_dir, res)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if ok else 3


def _dump(out_dir, res):
    path = os.path.join(out_dir, "arm16a_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
