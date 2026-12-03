#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10w of newton-tall-bodies (PREREG-FLOOR-VERIFY-SPLIT.md): the node-split floor of arm 10c (Lemma 7 of
PREREG-COUPLED-SPLIT.md) re-evaluated with directed rounding by a second, separately written programme.

The theorem is unchanged (COUPLED-BOUND.md Theorem 2 with Lemma 6, and Lemma 7). The floors graded on 2026-12-02
(GRADE-COUPLED-SPLIT.md), min J_inf >= 1.459 (assuming Bogosel's Theorem 6) and >= 1.440 (elementary), were computed
by `coupled_split.dp_split` in round-to-nearest double precision with a written rounding argument and a relative
safety factor of 1e-9. This file computes the same finite minimum (over index paths and node bits) so that every
floating-point step errs on the low side:

  * the cell charge c is `floor_verify.charge_lo` (drop rounded down, dt rounded up, numerator down, denominator up);
  * the node credit hc * s uses a slope s that is at most a subgradient of the cell integrand phi at the charged rate
    (`slope_lo`): the rate is rounded down, each branch derivative is rounded down, and the branch is chosen with
    directed comparisons; where the active branch cannot be decided the smaller derivative is used, which is a
    subgradient at a tie. Subgradients of a convex function are nondecreasing, so a subgradient at a rate below the
    charged rate is at most the left derivative there, and Lemma 7's tangent inequality holds with the smaller slope
    because the true drop is never below the charged drop;
  * hc is below every spacing of the area grid (the differences are exact; a relative 1e-12 is taken off);
  * every sum along a path is rounded down; the band is `floor_verify.band_v` (cap 2.0, every quantity rounded up;
    credits are nonnegative, so a transition outside the band still costs at least the cap on its own);
  * no state is skipped.

The computed value is therefore at most the exact minimum of Lemma 7's finite problem, and it is reported without
any safety factor. Feasibility tests are the published ones, loosened by the relative slack 1e-9.

Usage: python floor_verify_split.py OUT_DIR W|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/floor_verify_split_results.json after every run.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

import coupled_bound as cb
import coupled_split as cs
import floor_verify as fv

PI = math.pi
CAP_W = fv.CAP_V                 # 2.0: every coupled value of this programme is at most pi/2 (NOTE-ARM10-CEILING.md)
SLACK = cb.SLACK
dn = fv.dn
up = fv.up

# dp values (before the 1e-9 safety factor) printed by arm 10c on Inspiron (results10c/plan-C and plan-D stdout.txt)
PUBLISHED_DP = {
    ("elem", 100, 8000, False, False): 0.919169353013291,
    ("bogosel", 100, 8000, True, True): 1.435719622759023,
    ("bogosel", 400, 32000, True, True): 1.457936789996956,
    ("elem", 400, 32000, True, True): 1.440852788378794,
    ("bogosel", 800, 32000, True, True): 1.459581127620843,
}
PUBLISHED_FLOOR = {"bogosel": 1.459, "elem": 1.440}
CLOSED_FORM = cb.elementary_closed_form()

# (perimeter bound, N, M, coupling, constraints), cheapest first; the first run of each plan is its S0 run
PLANS = {
    "W": [("elem", 100, 8000, False, False), ("bogosel", 100, 8000, True, True),
          ("bogosel", 400, 32000, True, True), ("elem", 400, 32000, True, True),
          ("bogosel", 800, 32000, True, True)],
    "quick": [("elem", 30, 1500, False, False), ("bogosel", 20, 1000, True, True),
              ("elem", 40, 2000, True, True)],
}


def hc_of(a) -> float:
    """A number below every spacing a_j - a_(j-1) of the float area grid.

    np.diff is exact here (a_1 - 0, and Sterbenz for j >= 2: neighbours are within a factor 2); the minimum is then
    multiplied by (1 - 1e-12), which is far more than one rounding, so the result is strictly below every spacing."""
    g = np.diff(np.asarray(a, dtype=float))
    return float(np.min(g)) * (1.0 - 1e-12)


def slope_lo(ajm1, ak, aj, Uj, t1, dt_up, coupling=True):
    """A lower bound for a subgradient of phi at the charged rate w0 = max(0, a_(j-1) - a_k) / dt, with
    phi(w) = w^3 / min(U, t1 w + 2 a_j)^2 = max(g1, g2), g1 = w^3 / U^2, g2 = w^3 / (t1 w + 2 a_j)^2.

    Both branches are convex and nondecreasing on w >= 0 (COUPLED-BOUND.md, after Theorem 2; g2'' = 24 a^2 w /
    (t1 w + 2a)^4 >= 0), with g1' = 3 w^2 / U^2 and g2' = w^2 (t1 w + 6 a_j) / (t1 w + 2 a_j)^3. At any w the
    derivative of a branch that attains the max is a subgradient of phi, and at a tie so is the smaller one. The
    rate is rounded down (w <= w0), each derivative is rounded down, and the branch is decided with q = t1 w + 2 a_j
    bracketed between q_lo and q_up: U <= q_lo means g1 attains the max at w, U > q_up means g2 does, otherwise the
    smaller derivative is taken. Since subgradients of a convex function are nondecreasing, the result is at most
    the left derivative of phi at w0, which is a subgradient there. Zero when the drop is not positive."""
    ajm1 = np.asarray(ajm1, dtype=float)
    ak = np.asarray(ak, dtype=float)
    Uj = np.asarray(Uj, dtype=float)
    drop = np.maximum(dn(ajm1 - ak), 0.0)
    w = dn(drop / dt_up)
    w2 = dn(w * w)
    with np.errstate(divide="ignore", invalid="ignore"):
        g1 = dn(dn(3.0 * w2) / up(Uj * Uj))
        if coupling:
            aj = np.asarray(aj, dtype=float)
            tw = t1 * w
            q_lo = dn(dn(tw) + 2.0 * aj)              # 2 a is exact
            q_up = up(up(tw) + 2.0 * aj)
            num = dn(w2 * dn(q_lo + 4.0 * aj))        # 4 a is exact; q + 4a = t1 w + 6a
            den = up(up(q_up * q_up) * q_up)
            g2 = dn(num / den)
            s = np.where(Uj <= q_lo, g1, np.where(Uj > q_up, g2, np.minimum(g1, g2)))
        else:
            s = g1
    s = np.where(drop > 0.0, s, 0.0)
    return np.maximum(s, 0.0)


def credit_lo(ajm1, ak, aj, Uj, t1, dt_up, hc, coupling=True):
    """A lower bound for hc * s (the node credit of Lemma 7 when this cell's slope takes a node's spacing)."""
    return np.maximum(dn(hc * slope_lo(ajm1, ak, aj, Uj, t1, dt_up, coupling)), 0.0)


def dn_sum(x, y):
    """x + y rounded down where the sum is finite; an infinite (unreachable) sum stays infinite."""
    s = x + y
    return np.where(np.isfinite(s), dn(s), s)


def dp_verify_split(N, M, U, cap=CAP_W, coupling=True, constraints=True, keep_path=True, split=True):
    """Lower bound (directed rounding) for the minimum over index paths and node bits of Lemma 7's charge.

    State (k, b) at node i: k = area index, b = 1 if the node's spacing is credited to the NEXT cell, b = 0 if to
    the PREVIOUS cell; b_0 = 0, b_N = 1. A cell from (j, b_i) to (k, b_(i+1)) costs c + cr [b_i = 1] + cr [b_(i+1) = 0]
    with c the directed cell charge and cr the directed credit. split=False sets hc = 0 (the published programme of
    Lemma 6, as in floor_verify.dp_verify)."""
    a = cb.area_grid(M)
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(M)")
    am1 = np.concatenate(([0.0], a[:-1]))
    hc = hc_of(a) if split else 0.0
    hmin = float(dn(np.min(np.diff(a))))
    umax = float(np.max(U))
    t = cb.time_grid(N)
    sqpi = math.sqrt(PI)
    sq = np.sqrt(a)
    sqm1 = np.sqrt(am1)
    akS = a * (1.0 + SLACK) + SLACK               # left side of the area test, indexed by the target k
    V0 = np.full(M + 1, np.inf)
    V1 = np.full(M + 1, np.inf)
    V0[M] = 0.0                                   # A(0) = pi lies in (a[M-1], a[M]]; b_0 = 0
    if keep_path:
        ch0 = np.zeros((N, M + 1), dtype=np.int16)
        ch1 = np.zeros((N, M + 1), dtype=np.int16)
    bands = []
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt_up = float(up(t1 - t0))
        B = fv.band_v(dt_up, hmin, umax, cap, M)
        if keep_path and 2 * B + 1 > 32767:
            raise ValueError("band too wide for int16 back-pointers")
        bands.append(B)
        r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
        ar2 = am1 * r2                            # right side of the area test, indexed by the source j
        use_d = constraints and t0 > 0
        if use_d:
            lhs = (sqpi - sq) / t0                # <= D(t0), indexed by j
            rhs = (sqpi - sqm1) / t1              # >= D(t1), indexed by k
            c1 = 1.0 + np.abs(lhs)
            absr = np.abs(rhs)
        best0 = np.full(M + 1, np.inf)            # indexed by the target k, target bit 0
        best1 = np.full(M + 1, np.inf)            # target bit 1
        if keep_path:
            arg0 = np.zeros(M + 1, dtype=np.int16)
            arg1 = np.zeros(M + 1, dtype=np.int16)
        for d in range(B + 1):                    # source j = k + d
            n = M + 1 - d
            js = slice(d, M + 1)
            ks = slice(0, n)
            if d <= 1:                            # a_(j-1) - a_k <= 0: charge 0, slope 0, the bit is free
                v0s, v1s = V0[js], V1[js]
                src = v1s < v0s
                W = np.minimum(v0s, v1s)
                cr = None
            else:
                c = fv.charge_lo(am1[js], a[ks], a[js], U[js], t1, dt_up, coupling)
                cr = credit_lo(am1[js], a[ks], a[js], U[js], t1, dt_up, hc, coupling)
                v0s = V0[js]
                alt = dn_sum(V1[js], cr)          # source bit 1: this cell pays for the previous node's spacing
                src = alt < v0s
                W = dn_sum(np.minimum(v0s, alt), c)
            if constraints:
                feas = akS[ks] >= ar2[js]
                if use_d:
                    feas &= lhs[js] <= rhs[ks] + SLACK * (c1[js] + absr[ks])
                W = np.where(feas, W, np.inf)
            W0 = W if cr is None else dn_sum(W, cr)   # target bit 0: this cell also pays for the next node's spacing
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
        V0 = np.minimum(best0, cap)               # transitions outside the band cost >= cap on their own
        V1 = np.minimum(best1, cap)
        if keep_path:
            ch0[i] = arg0
            ch1[i] = arg1
    value = float(V1[0])                          # b_N = 1
    out = {"N": N, "M": M, "coupling": coupling, "constraints": constraints, "cap": cap, "split": split,
           "hc": hc, "value_directed": value, "hit_cap": bool(value >= cap), "max_band": int(max(bands))}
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


def run_key(kind, N, M, coupling, constraints):
    return cs.run_key(kind, N, M, coupling, constraints)


def run_one(kind, N, M, coupling, constraints, ucache):
    a = cb.area_grid(M)
    key = (kind, M)
    if key not in ucache:
        ucache[key] = np.asarray(cb.U_KINDS[kind](a), dtype=float)
    U = ucache[key]
    t0 = time.time()
    r = dp_verify_split(N, M, U, coupling=coupling, constraints=constraints)
    seconds = time.time() - t0
    value = r["value_directed"]
    path = r.pop("path_idx")
    bits = r.pop("bits")
    rec = cs.recompute_split(N, M, U, path, bits, coupling, constraints)   # round to nearest, scalar reference
    known = {}
    for name, prof, truth in cs.KNOWN:
        pc = cs.profile_costs(N, M, U, prof, coupling, constraints)
        known[name] = {k: pc[k] for k in ("plain", "split", "jensen", "feasible")}
        known[name]["upper_truth"] = truth
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    pub = PUBLISHED_DP.get((kind, N, M, coupling, constraints))
    rel_pub = None if pub is None else (value - pub) / pub
    checks = {
        "path_recomputed_close": bool(rel <= 1e-11),
        "value_not_above_path": bool(value <= rec["cost"] * (1.0 + 1e-12)),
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
              "path_recomputed": rec["cost"], "path_rel_diff": rel, "path_bad_steps": rec["bad_steps"],
              "published_dp": pub, "published_signed_rel_diff": rel_pub, "known_paths": known,
              "checks": checks, "ok": all(checks.values()), "bits_to_next": int(sum(bits))})
    return r


def floor3(v):
    """Round down to 3 decimals (never up)."""
    return math.floor(v * 1000.0) / 1000.0


def summarise(res, plan):
    runs = res["runs"]
    reasons = [("%s: %s" % (r["key"], ",".join(k for k, v in r["checks"].items() if not v)))
               for r in runs if not r["ok"]]
    s0 = [r["checks"]["S0_below_closed_form"] for r in runs if "S0_below_closed_form" in r["checks"]]
    if not s0:
        reasons.append("no S0 run in this plan")
    vals = {r["key"]: r["value_directed"] for r in runs}
    bog = [r["value_directed"] for r in runs if r["ok"] and r["U"] == "bogosel" and r["coupling"] and r["constraints"]]
    elem = [r["value_directed"] for r in runs if r["ok"] and r["U"] == "elem" and r["coupling"] and r["constraints"]]
    rels = [r["published_signed_rel_diff"] for r in runs if r["published_signed_rel_diff"] is not None]
    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "S0": all(s0) if s0 else None,
        "values_directed": vals,
        "bogosel_best": max(bog) if bog else None,
        "elem_best": max(elem) if elem else None,
        "floor_bogosel_3dp": floor3(max(bog)) if bog else None,
        "floor_elem_3dp": floor3(max(elem)) if elem else None,
        "confirms_1.459": (max(bog) >= PUBLISHED_FLOOR["bogosel"]) if bog else None,
        "confirms_1.440": (max(elem) >= PUBLISHED_FLOOR["elem"]) if elem else None,
        "max_abs_rel_diff_vs_published_dp": max(abs(x) for x in rels) if rels else None,
        "PW1_all_within_1e-12_of_published_dp": all(abs(x) <= 1e-12 for x in rels) if rels else None,
        "PW2_directed_below_published_in_every_run": all(x <= 0.0 for x in rels) if rels else None,
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: floor_verify_split.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 10w, pre-registered in PREREG-FLOOR-VERIFY-SPLIT.md",
           "theorem": "COUPLED-BOUND.md Theorem 2 and Lemma 6; Lemma 7 of PREREG-COUPLED-SPLIT.md (unchanged)",
           "constants": {"CAP_W": CAP_W, "SLACK": SLACK, "UP": cb.UP, "record_hi": cb.RECORD_HI,
                         "closed_form": CLOSED_FORM},
           "plan": plan, "runs": []}
    ucache = {}
    for kind, N, M, cpl, con in PLANS[plan]:
        r = run_one(kind, N, M, cpl, con, ucache)
        res["runs"].append(r)
        print("RUN", r["key"], "value_directed=%.15f" % r["value_directed"], "ok=%s" % r["ok"],
              "band=%d" % r["max_band"], "hc=%.6e" % r["hc"], "bits1=%d" % r["bits_to_next"],
              "published_dp=%s" % r["published_dp"],
              "rel=%s" % (None if r["published_signed_rel_diff"] is None
                          else "%.2e" % r["published_signed_rel_diff"]),
              "s=%.1f" % r["seconds"], flush=True)
        kp = r["known_paths"]
        print("CHECK", r["key"], json.dumps(r["checks"]), "path_rel=%.2e" % r["path_rel_diff"],
              " ".join("%s=%.9f/%.9f/%.9f" % (n, kp[n]["plain"], kp[n]["split"], kp[n]["jensen"]) for n in kp),
              flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "floor_verify_split_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
