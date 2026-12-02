#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10c of newton-tall-bodies (PREREG-COUPLED-SPLIT.md): the published coupled floor with a node-split
correction that gives back the area-grid loss of Lemma 6.

The theorem is COUPLED-BOUND.md Theorem 2. Lemma 6 there charges each cell [t_i, t_(i+1)] with
Delta phi(x0 / Delta), x0 = max(0, a_(j-1) - a_k), although the true drop is x = e_i + x0 + f_(i+1) with
e_i = A(t_i) - a_(j-1) >= 0 and f_(i+1) = a_k - A(t_(i+1)) >= 0. At every interior node t_i the two pieces
of the same area cell satisfy f_i + e_i = a_(j_i) - a_(j_i - 1) >= hc (hc: the smallest spacing of the float
area grid, nudged down). Lemma 7 of PREREG-COUPLED-SPLIT.md shows (convexity: tangent line at x0)

    cost of a real body >= sum_i Delta phi_i(x0_i / Delta) + sum_(interior nodes) hc min(s_(i-1), s_i),

with s_i = phi_i'(x0_i / Delta) >= 0 (a subgradient of the cell's integrand at the charged rate). The
minimum over each node's split is linear, so it is attained at an end: one bit per node says which
neighbouring cell takes the node's spacing. `dp_split` minimises over index paths AND bits by dynamic
programming on states (area index, bit). With split=False it is exactly the published programme.

Usage: python coupled_split.py OUT_DIR C|D|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/coupled_split_results.json after every run.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

import coupled_bound as cb

PI = math.pi
CAP_SPLIT = 1.75                      # > pi/2 + 0.17: every coupled value here is <= pi/2 (ceiling path)
SAFETY = cb.SAFETY                    # reported bound = computed value * (1 - 1e-9)
SLACK = cb.SLACK
CLOSED_FORM = cb.elementary_closed_form()   # 0.92449..., exact continuum minimum without coupling/constraints
# published values of the uncorrected programme (COUPLED-BOUND.md, results10 / compete newton-coupled-v1)
PUBLISHED = {"bogosel_100_8000": 1.403805482, "bogosel_200_16000": 1.4179085187920013,
             "elem_200_16000": 1.402144090, "elem_100_8000_unc": 0.886057}

# (perimeter bound, N, M, coupling, constraints), cheapest first
PLANS = {
    "C": [("elem", 100, 8000, False, False), ("bogosel", 100, 8000, True, True),
          ("bogosel", 200, 16000, True, True), ("elem", 200, 16000, True, True),
          ("bogosel", 400, 32000, True, True)],
    "D": [("elem", 60, 4000, False, False), ("bogosel", 200, 32000, True, True),
          ("bogosel", 400, 16000, True, True), ("elem", 400, 32000, True, True),
          ("bogosel", 800, 32000, True, True), ("bogosel", 400, 64000, True, True)],
    "quick": [("elem", 30, 1500, False, False), ("bogosel", 20, 1000, True, True),
              ("elem", 40, 2000, True, True)],
}


def run_key(kind, N, M, coupling, constraints):
    tag = "" if (coupling and constraints) else ("_unc" if not (coupling or constraints) else
                                                  "_c%d%d" % (int(coupling), int(constraints)))
    return "%s_%d_%d%s" % (kind, N, M, tag)


def min_spacing(a) -> float:
    """A lower bound for every a_j - a_(j-1), j = 1..M, of the float grid.

    np.diff is exact here: a_1 - a_0 = a_1, and for j >= 2 the two doubles are within a factor 2 of each other
    (Sterbenz). The result is nudged down by a relative 1e-12."""
    g = np.diff(np.asarray(a, dtype=float))
    return float(np.min(g)) * (1.0 - 1e-12)


def band_width(dt: float, h: float, M: int, cap: float = CAP_SPLIT) -> int:
    """B such that every transition with j - k > B costs at least cap on its own (credits are >= 0)."""
    umax = 2 * PI * cb.UP
    need = (cap * umax ** 2 * dt ** 2) ** (1.0 / 3.0)
    return min(M, int(math.ceil(need / h)) + 2)


def edge_slope(t0, t1, aj, ajm1, ak, Uj, coupling=True):
    """Scalar reference: phi'(w0) at the charged rate w0 = max(0, a_(j-1) - a_k) / Delta (0 when w0 = 0).

    phi(w) = w^3 / min(U, t1 w + 2 a_j)^2 = max(w^3/U^2, w^3/(t1 w + 2 a_j)^2); the gradient of the branch
    that is active at w0 is a subgradient there."""
    dt = t1 - t0
    drop = max(0.0, ajm1 - ak)
    if drop <= 0.0:
        return 0.0
    w = drop / dt
    if coupling:
        q = t1 * w + 2 * aj
        if Uj <= q:
            return 3 * w * w / (Uj * Uj)
        return w * w * (q + 4 * aj) / (q * q * q)      # d/dw w^3 (t w + c)^-2 = w^2 (t w + 3c)/(t w + c)^3
    return 3 * w * w / (Uj * Uj)


def dp_split(N, M, U, coupling=True, constraints=True, cap=CAP_SPLIT, keep_path=False, split=True):
    """Minimum over index paths and node bits of Lemma 7's charge (PREREG-COUPLED-SPLIT.md).

    State (k, b) at node i: k = area index, b = 1 if the node's spacing is credited to the NEXT cell (through
    e_i), b = 0 if to the PREVIOUS cell (through f_i). b_0 = 0 (cell 0 gets no start credit; e_0 >= 0 is
    dropped) and b_N = 1 (f_N = 0). A cell from (j, b_i) to (k, b_(i+1)) costs c + cr [b_i = 1] + cr [b_(i+1) = 0]
    with c the published charge and cr = hc * slope. split=False sets hc = 0 (the published programme)."""
    a = cb.area_grid(M)
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(M)")
    h = cb.A_TOP / M
    hc = min_spacing(a) if split else 0.0
    am1 = np.empty_like(a)
    am1[0] = 0.0
    am1[1:] = a[:-1]
    two_a = 2.0 * a
    four_a = 4.0 * a
    sqpi = math.sqrt(PI)
    sq = np.sqrt(a)
    sqm1 = np.sqrt(am1)
    akS = a * (1.0 + SLACK) + SLACK
    t = cb.time_grid(N)
    V0 = np.full(M + 1, np.inf)
    V1 = np.full(M + 1, np.inf)
    V0[M] = 0.0
    if keep_path:
        ch0 = np.zeros((N, M + 1), dtype=np.int16)
        ch1 = np.zeros((N, M + 1), dtype=np.int16)
    bands = []
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt = t1 - t0
        B = band_width(dt, h, M, cap)
        if keep_path and 2 * B + 1 > 32767:
            raise ValueError("band too wide for int16 back-pointers")
        bands.append(B)
        r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
        ar2 = am1 * r2
        use_d = constraints and t0 > 0
        if use_d:
            lhs = (sqpi - sq) / t0
            rhs = (sqpi - sqm1) / t1
            c1 = 1.0 + np.abs(lhs)
            absr = np.abs(rhs)
        Vmin = np.minimum(V0, V1)
        active = Vmin < cap
        jlo = int(np.argmax(active)) if bool(active.any()) else M + 1
        best0 = np.full(M + 1, np.inf)
        best1 = np.full(M + 1, np.inf)
        if keep_path:
            arg0 = np.zeros(M + 1, dtype=np.int16)
            arg1 = np.zeros(M + 1, dtype=np.int16)
        for d in range(B + 1):
            s = max(d, jlo)
            if s > M:
                break
            k0 = s - d
            n = M + 1 - s
            ks = slice(k0, k0 + n)
            if d == 0:
                src = V1[s:] < V0[s:]
                W = Vmin[s:].copy()                 # no drop: charge 0, slope 0
                cr = None
            else:
                w = (am1[s:] - a[ks]) / dt
                Uj = U[s:]
                if coupling:
                    q = t1 * w + two_a[s:]
                    useU = Uj <= q
                    den = np.where(useU, Uj, q)     # = min(U, q), the published denominator
                    slope = np.where(useU, 3.0 * w * w / (Uj * Uj), w * w * (q + four_a[s:]) / (q * q * q))
                else:
                    den = Uj
                    slope = 3.0 * w * w / (Uj * Uj)
                c = (dt * (w * w * w)) / (den * den)
                cr = slope * hc
                v0s = V0[s:]
                alt = V1[s:] + cr
                src = alt < v0s
                W = np.minimum(v0s, alt) + c
            if constraints:
                feas = akS[ks] >= ar2[s:]
                if use_d:
                    feas &= lhs[s:] <= rhs[ks] + SLACK * (c1[s:] + absr[ks])
                W[~feas] = np.inf
            W0 = W if cr is None else W + cr        # target bit 0: this cell also takes the next node's spacing
            b1 = best1[ks]
            b0 = best0[ks]
            if keep_path:
                code = (2 * d + src.astype(np.int16)).astype(np.int16)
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
        V0 = np.minimum(best0, cap)
        V1 = np.minimum(best1, cap)
        if keep_path:
            ch0[i] = arg0
            ch1[i] = arg1
    value = float(V1[0])                            # b_N = 1
    out = {"N": N, "M": M, "coupling": coupling, "constraints": constraints, "cap": cap, "split": split,
           "hc": hc, "h": h, "dp_value": value, "bound_lo": min(value, cap) * (1.0 - SAFETY),
           "hit_cap": bool(value >= cap), "max_band": int(max(bands))}
    if keep_path:
        k, b = 0, 1
        path, bits = [0], [1]
        for i in range(N - 1, -1, -1):
            code = int((ch1 if b == 1 else ch0)[i][k])
            k, b = k + (code >> 1), code & 1
            path.append(k)
            bits.append(b)
        path.reverse()
        bits.reverse()
        out["path_idx"] = path
        out["bits"] = bits
    return out


def recompute_split(N, M, U, path, bits, coupling=True, constraints=True, split=True):
    """Charge and feasibility of (index path, bits) with the scalar reference functions."""
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    hc = min_spacing(a) if split else 0.0
    t = cb.time_grid(N)
    total, feasible, bad = 0.0, True, []
    for i in range(N):
        j, k = path[i], path[i + 1]
        t0, t1 = float(t[i]), float(t[i + 1])
        ok = k <= j and cb.edge_feasible(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(am1[k]),
                                         constraints)
        if not ok:
            feasible = False
            bad.append(i)
        c = cb.edge_cost(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
        sl = edge_slope(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
        total += c + sl * hc * (1 if bits[i] == 1 else 0) + sl * hc * (1 if bits[i + 1] == 0 else 0)
    return {"cost": total, "feasible": feasible, "bad_steps": bad[:10],
            "starts_at_top": path[0] == M, "ends_at_zero": path[-1] == 0,
            "bits_ends_ok": bits[0] == 0 and bits[-1] == 1}


def profile_costs(N, M, U, A_of_t, coupling=True, constraints=True):
    """For an explicit nonincreasing area profile A(t) with A(0) = pi, A(1) = 0, on the grids of the programme:

    plain  = the published Lemma 6 charge of its index path,
    split  = Lemma 7's charge with the best bits (closed form: plain + sum hc min(s_(i-1), s_i)),
    jensen = sum_i Delta phi_i(x_i / Delta) with the TRUE drops x_i (the quantity both lemmas bound from below).
    Lemma 7 says plain <= split <= jensen; the tests and every run check it."""
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    hc = min_spacing(a)
    t = cb.time_grid(N)
    A = [float(A_of_t(float(x))) for x in t]
    idx = [int(np.searchsorted(a, x, side="left")) for x in A]
    plain, jensen, slopes, feasible = 0.0, 0.0, [], True
    for i in range(N):
        j, k = idx[i], idx[i + 1]
        t0, t1 = float(t[i]), float(t[i + 1])
        if k > j or not cb.edge_feasible(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(am1[k]),
                                         constraints):
            feasible = False
        plain += cb.edge_cost(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
        slopes.append(edge_slope(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling))
        dt = t1 - t0
        jensen += dt * cb.lam(t1, float(a[j]), (A[i] - A[i + 1]) / dt, float(U[j]), coupling)
    credit = sum(hc * min(slopes[i - 1], slopes[i]) for i in range(1, N))
    return {"plain": plain, "split": plain + credit, "jensen": jensen, "feasible": feasible,
            "start_index": idx[0], "end_index": idx[-1]}


def ceiling_area(t):
    return PI * (1.0 - t)


KNOWN = (("cone", cb.cone_area, PI), ("radial", cb.radial_area, 27 * PI / 32), ("ceiling", ceiling_area, PI / 2))


def run_one(kind, N, M, coupling, constraints, ucache):
    a = cb.area_grid(M)
    key = (kind, M)
    t_u = time.time()
    if key not in ucache:
        ucache[key] = np.asarray(cb.U_KINDS[kind](a), dtype=float)
    U = ucache[key]
    u_seconds = time.time() - t_u
    t0 = time.time()
    r = dp_split(N, M, U, coupling, constraints, keep_path=True)
    seconds = time.time() - t0
    value = r["dp_value"]
    path = r.pop("path_idx")
    bits = r.pop("bits")
    rec = recompute_split(N, M, U, path, bits, coupling, constraints)
    known = {}
    for name, prof, truth in KNOWN:
        pc = profile_costs(N, M, U, prof, coupling, constraints)
        known[name] = {k: pc[k] for k in ("plain", "split", "jensen", "feasible")}
        known[name]["upper_truth"] = truth
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    checks = {
        "path_recomputed_matches": bool(rel <= 1e-12),
        "path_feasible": bool(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"]
                              and rec["bits_ends_ok"]),
        "known_paths_feasible": all(v["feasible"] for v in known.values()),
        "below_known_paths": all(value <= v["split"] + 1e-12 for v in known.values()),
        "known_plain_le_split_le_jensen": all(v["plain"] <= v["split"] + 1e-15
                                              and v["split"] <= v["jensen"] * (1 + 1e-12) + 1e-15
                                              for v in known.values()),
        "known_below_truth": all(v["split"] <= v["upper_truth"] + 1e-9 for v in known.values()),
        "ceiling_S1": bool(value <= PI / 2 + 1e-9),
        "below_record": bool(value < cb.RECORD_HI),
        "no_cap": not r["hit_cap"],
    }
    if not coupling and not constraints:
        checks["S0_below_closed_form"] = bool(value <= CLOSED_FORM + 1e-12)
    r.update({"U": kind, "key": run_key(kind, N, M, coupling, constraints), "seconds": round(seconds, 1),
              "u_seconds": round(u_seconds, 1), "path_recomputed": rec["cost"], "path_rel_diff": rel,
              "path_bad_steps": rec["bad_steps"], "known_paths": known, "checks": checks,
              "ok": all(checks.values()), "bits_to_next": int(sum(bits)), "area_rounding_Nh": N * cb.A_TOP / M})
    t = cb.time_grid(N)
    stride = max(1, N // 100)
    r["path_t"] = [float(t[i]) for i in range(0, N + 1, stride)]
    r["path_a"] = [float(a[path[i]]) for i in range(0, N + 1, stride)]
    return r


def summarise(res, plan):
    runs = res["runs"]
    val = {r["key"]: r["bound_lo"] for r in runs}
    reasons = [("%s: %s" % (r["key"], ",".join(k for k, v in r["checks"].items() if not v)))
               for r in runs if not r["ok"]]
    s0 = [r["checks"]["S0_below_closed_form"] for r in runs if "S0_below_closed_form" in r["checks"]]
    if not s0:
        reasons.append("no S0 run in this plan")
    bog = [r["bound_lo"] for r in runs if r["ok"] and r["U"] == "bogosel" and r["coupling"] and r["constraints"]]
    elem = [r["bound_lo"] for r in runs if r["ok"] and r["U"] == "elem" and r["coupling"] and r["constraints"]]

    def g(k):
        return val.get(k)

    def pred(cond, *ks):
        return None if any(g(k) is None for k in ks) else bool(cond(*[g(k) for k in ks]))

    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "S0": all(s0) if s0 else None,
        "bogosel_best": max(bog) if bog else None,
        "elem_best": max(elem) if elem else None,
        "values": val,
        "published_uncorrected": PUBLISHED,
        "PS1_bogosel_200_16000_ge_1.4329": pred(lambda x: x >= 1.4329, "bogosel_200_16000"),
        "PS2_unc_elem_100_8000_ge_0.915": pred(lambda x: x >= 0.915, "elem_100_8000_unc"),
        "PS3_bogosel_best_ge_1.445_this_plan": None if not bog else max(bog) >= 1.445,
        "PS4_elem_200_16000_ge_1.420": pred(lambda x: x >= 1.420, "elem_200_16000"),
        "PS5_400x32000_minus_200x16000_in_0.003_0.012": pred(lambda x, y: 0.003 <= x - y <= 0.012,
                                                             "bogosel_400_32000", "bogosel_200_16000"),
        "PS6_200x32000_minus_200x16000_le_0.004": None,          # spans plans C and D; graded by hand
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: coupled_split.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 10c, pre-registered in PREREG-COUPLED-SPLIT.md",
           "theorem": "COUPLED-BOUND.md Theorem 2; Lemma 7 of PREREG-COUPLED-SPLIT.md (node-split charge)",
           "constants": {"CAP_SPLIT": CAP_SPLIT, "SAFETY": SAFETY, "SLACK": SLACK, "UP": cb.UP,
                         "record_hi": cb.RECORD_HI, "closed_form": CLOSED_FORM}, "plan": plan, "runs": []}
    ucache = {}
    for kind, N, M, cpl, con in PLANS[plan]:
        r = run_one(kind, N, M, cpl, con, ucache)
        res["runs"].append(r)
        print("RUN", r["key"], "bound_lo=%.9f" % r["bound_lo"], "dp=%.15f" % r["dp_value"],
              "ok=%s" % r["ok"], "band=%d" % r["max_band"], "Nh=%.5f" % r["area_rounding_Nh"],
              "bits1=%d" % r["bits_to_next"], "s=%.1f" % r["seconds"], flush=True)
        kp = r["known_paths"]
        print("CHECK", r["key"], json.dumps(r["checks"]), "rel=%.2e" % r["path_rel_diff"],
              " ".join("%s=%.9f/%.9f/%.9f" % (n, kp[n]["plain"], kp[n]["split"], kp[n]["jensen"]) for n in kp),
              flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "coupled_split_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
