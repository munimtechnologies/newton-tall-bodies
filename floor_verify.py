#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10v of newton-tall-bodies (PREREG-FLOOR-VERIFY.md): the published all-bodies floor re-evaluated with
directed rounding by a second, separately written programme.

The theorem is unchanged (COUPLED-BOUND.md, Theorem 2 and Lemma 6). The floors published on 2026-12-02,
min J_inf >= 1.442 (assuming Bogosel's Theorem 6) and >= 1.426 (elementary), were computed by `coupled_fine.dp_fast`
in round-to-nearest double precision, with a written rounding argument and a relative safety factor of 1e-9.
This file computes the same finite minimum so that every floating-point step errs on the low side:

  * every cell charge is evaluated as drop^3 / min(U dt, t1 drop + 2 a dt)^2 (the same number as
    dt w^3 / min(U, t1 w + 2 a)^2 with w = drop / dt), which increases with the drop and decreases with dt;
    it is evaluated at a drop rounded down and a dt rounded up, numerator rounded down, denominator up;
  * every sum along a path is rounded down;
  * the band of transitions kept is derived again here, with its own cap (2.0 instead of 1.75) and every
    quantity in the band argument rounded up, so it is wider than the published programme's band;
  * no state is skipped.

IEEE-754 basic operations (+, -, *, /) round to nearest, so the exact result of each lies between the previous and
the next double of the computed one; `dn` and `up` step to those neighbours. The computed value is therefore at
most the exact minimum of the finite problem, and it is reported without any safety factor. Feasibility tests are
the published ones, loosened by the relative slack 1e-9, which is far larger than their rounding error, so no
transition that is feasible in exact arithmetic is removed.

Usage: python floor_verify.py OUT_DIR V|quick
Prints RUN, CHECK and SUMMARY lines; writes OUT_DIR/floor_verify_results.json after every run.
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
CAP_V = 2.0                      # every value of this programme is at most pi/2 (NOTE-ARM10-CEILING.md)
SLACK = cb.SLACK

# dp values (before the safety factor) printed by compete newton-coupled-fine-b-v1, results10b/plan-B/stdout.txt
PUBLISHED_DP = {
    ("bogosel", 100, 8000): 1.403805483304161,
    ("bogosel", 400, 64000): 1.442457937303701,
    ("elem", 200, 64000): 1.426660084733568,
}
PUBLISHED_FLOOR = {"bogosel": 1.442, "elem": 1.426}

PLANS = {
    "V": [("bogosel", 100, 8000), ("bogosel", 400, 64000), ("elem", 200, 64000)],
    "quick": [("bogosel", 20, 1000), ("elem", 20, 2000)],
}


def dn(x):
    """The next double towards -inf (a lower bound for the exact result of one correctly rounded operation)."""
    return np.nextafter(x, -np.inf)


def up(x):
    """The next double towards +inf."""
    return np.nextafter(x, np.inf)


def charge_lo(ajm1, ak, aj, Uj, t1, dt_up, coupling=True):
    """A lower bound for Lemma 6's charge of the cell [t0, t1] for source index j and target index k.

    The charge is dt w^3 / min(U_j, t1 w + 2 a_j)^2 with w = max(0, a_(j-1) - a_k) / dt, i.e.
    drop^3 / min(U_j dt, t1 drop + 2 a_j dt)^2. It increases with drop and decreases with dt, so it is evaluated
    at drop rounded down and at dt_up >= dt, with the numerator rounded down and the denominator rounded up."""
    drop = dn(np.asarray(ajm1, dtype=float) - np.asarray(ak, dtype=float))
    drop = np.maximum(drop, 0.0)
    num = dn(dn(drop * drop) * drop)
    den = up(np.asarray(Uj, dtype=float) * dt_up)
    if coupling:
        two_a_dt = up((2.0 * np.asarray(aj, dtype=float)) * dt_up)      # 2 a is exact
        den = np.minimum(den, up(up(t1 * drop) + two_a_dt))
    with np.errstate(divide="ignore", invalid="ignore"):
        c = dn(num / up(den * den))
    c = np.where(drop > 0.0, c, 0.0)
    return np.maximum(c, 0.0)                     # the exact charge is >= 0


def band_v(dt_up, hmin, umax, cap, M):
    """B such that every transition with j - k > B has exact charge >= cap.

    For d = j - k >= B + 1 the drop a_(j-1) - a_k is a sum of d - 1 >= B spacings, each >= hmin, so it is
    >= need, and the charge is >= drop^3 / (dt umax)^2 >= need^3 / (dt umax)^2 >= cap, because need^3 >=
    q >= cap umax^2 dt_up^2 (q rounded up, the cube root nudged up by 1e-12, far above pow's error)."""
    q = up(up(up(umax * umax) * cap) * up(dt_up * dt_up))
    need = float(q) ** (1.0 / 3.0) * (1.0 + 1e-12)
    B = int(math.ceil(need / hmin * (1.0 + 1e-12))) + 2
    return min(M, B)


def dp_verify(N, M, U, cap=CAP_V, coupling=True, constraints=True, keep_path=True):
    """Lower bound (directed rounding) for the minimum of Lemma 6's finite problem on coupled_bound's grids."""
    a = cb.area_grid(M)
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(M)")
    am1 = np.concatenate(([0.0], a[:-1]))
    hmin = float(dn(np.min(np.diff(a))))          # the spacings are exact (Sterbenz); stepped down anyway
    umax = float(np.max(U))
    t = cb.time_grid(N)
    sqpi = math.sqrt(PI)
    sq = np.sqrt(a)
    sqm1 = np.sqrt(am1)
    akS = a * (1.0 + SLACK) + SLACK               # left side of the area test, indexed by the target k
    V = np.full(M + 1, np.inf)
    V[M] = 0.0                                    # A(0) = pi lies in (a[M-1], a[M]]
    choice = np.zeros((N, M + 1), dtype=np.int16) if keep_path else None
    bands = []
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt_up = float(up(t1 - t0))
        B = band_v(dt_up, hmin, umax, cap, M)
        if keep_path and B > 32767:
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
        best = np.full(M + 1, np.inf)             # indexed by the target k
        arg = np.zeros(M + 1, dtype=np.int16) if keep_path else None
        for d in range(B + 1):                    # source j = k + d
            n = M + 1 - d
            js = slice(d, M + 1)
            ks = slice(0, n)
            if d <= 1:
                tot = V[js].copy()                # a_(j-1) - a_k <= 0: charge 0
            else:
                tot = dn(V[js] + charge_lo(am1[js], a[ks], a[js], U[js], t1, dt_up, coupling))
            if constraints:
                feas = akS[ks] >= ar2[js]
                if use_d:
                    feas &= lhs[js] <= rhs[ks] + SLACK * (c1[js] + absr[ks])
                tot[~feas] = np.inf
            bv = best[ks]
            if keep_path:
                upd = tot < bv
                bv[upd] = tot[upd]
                av = arg[ks]
                av[upd] = d
            else:
                np.minimum(bv, tot, out=bv)
        V = np.minimum(best, cap)                 # transitions outside the band cost >= cap on their own
        if keep_path:
            choice[i] = arg
    value = float(V[0])
    out = {"N": N, "M": M, "coupling": coupling, "constraints": constraints, "cap": cap,
           "value_directed": value, "hit_cap": bool(value >= cap), "max_band": int(max(bands))}
    if keep_path:
        path = [0]
        for i in range(N - 1, -1, -1):
            k = path[-1]
            path.append(k + int(choice[i][k]))
        path.reverse()
        out["path_idx"] = path
    return out


def recompute_path(N, M, U, path, coupling=True, constraints=True):
    """Cost (round to nearest) and feasibility of an index path with coupled_bound's scalar reference functions."""
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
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
        total += cb.edge_cost(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
    return {"cost": total, "feasible": feasible, "bad_steps": bad[:10],
            "starts_at_top": path[0] == M, "ends_at_zero": path[-1] == 0}


def ceiling_area(t):
    return PI * (1.0 - t)


def run_one(kind, N, M, ucache):
    a = cb.area_grid(M)
    key = (kind, M)
    if key not in ucache:
        ucache[key] = np.asarray(cb.U_KINDS[kind](a), dtype=float)
    U = ucache[key]
    t0 = time.time()
    r = dp_verify(N, M, U)
    seconds = time.time() - t0
    value = r["value_directed"]
    path = r.pop("path_idx")
    rec = recompute_path(N, M, U, path)
    known = {}
    for name, prof in (("cone", cb.cone_area), ("radial", cb.radial_area), ("ceiling", ceiling_area)):
        pc = cb.path_cost(N, M, lambda arr: U, prof)
        known[name] = {"cost": pc["cost"], "feasible": pc["feasible"]}
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    pub = PUBLISHED_DP.get((kind, N, M))
    rel_pub = None if pub is None else abs(value - pub) / pub
    checks = {
        "path_recomputed_close": bool(rel <= 1e-11),
        "value_not_above_path": bool(value <= rec["cost"] * (1.0 + 1e-12)),
        "path_feasible": bool(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"]),
        "known_paths_feasible": all(v["feasible"] for v in known.values()),
        "below_known_paths": all(value <= v["cost"] + 1e-12 for v in known.values()),
        "ceiling_S1": bool(value <= PI / 2 + 1e-9),
        "below_record": bool(value < cb.RECORD_HI),
        "no_cap": not r["hit_cap"],
        "matches_published_dp": bool(rel_pub is None or rel_pub <= 1e-11),
    }
    r.update({"U": kind, "seconds": round(seconds, 1), "path_recomputed": rec["cost"], "path_rel_diff": rel,
              "path_bad_steps": rec["bad_steps"], "published_dp": pub, "published_rel_diff": rel_pub,
              "known_paths": known, "checks": checks, "ok": all(checks.values())})
    return r


def floor3(v):
    """Round down to 3 decimals (never up)."""
    return math.floor(v * 1000.0) / 1000.0


def summarise(res, plan):
    runs = res["runs"]
    reasons = [("%s %d %d: %s" % (r["U"], r["N"], r["M"], ",".join(k for k, v in r["checks"].items() if not v)))
               for r in runs if not r["ok"]]
    vals = {(r["U"], r["N"], r["M"]): r["value_directed"] for r in runs if r["ok"]}
    best = {}
    for (kind, _, _), v in vals.items():
        best[kind] = max(best.get(kind, 0.0), v)
    rels = [r["published_rel_diff"] for r in runs if r["published_rel_diff"] is not None]
    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "values_directed": {"%s_%d_%d" % k: v for k, v in vals.items()},
        "bogosel_best": best.get("bogosel"),
        "elem_best": best.get("elem"),
        "floor_bogosel_3dp": None if "bogosel" not in best else floor3(best["bogosel"]),
        "floor_elem_3dp": None if "elem" not in best else floor3(best["elem"]),
        "confirms_1.442": None if "bogosel" not in best else best["bogosel"] >= PUBLISHED_FLOOR["bogosel"],
        "confirms_1.426": None if "elem" not in best else best["elem"] >= PUBLISHED_FLOOR["elem"],
        "max_rel_diff_vs_published_dp": max(rels) if rels else None,
        "PV1_all_within_1e-12_of_published_dp": None if not rels else all(x <= 1e-12 for x in rels),
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: floor_verify.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 10v, pre-registered in PREREG-FLOOR-VERIFY.md",
           "theorem": "COUPLED-BOUND.md Theorem 2 and Lemma 6 (unchanged)",
           "constants": {"CAP_V": CAP_V, "SLACK": SLACK, "UP": cb.UP, "record_hi": cb.RECORD_HI},
           "plan": plan, "runs": []}
    ucache = {}
    for kind, N, M in PLANS[plan]:
        r = run_one(kind, N, M, ucache)
        res["runs"].append(r)
        print("RUN", kind, N, M, "value_directed=%.15f" % r["value_directed"], "ok=%s" % r["ok"],
              "band=%d" % r["max_band"], "published_dp=%s" % r["published_dp"],
              "rel=%s" % (None if r["published_rel_diff"] is None else "%.2e" % r["published_rel_diff"]),
              "s=%.1f" % r["seconds"], flush=True)
        print("CHECK", kind, N, M, json.dumps(r["checks"]), "path_rel=%.2e" % r["path_rel_diff"],
              "cone=%.9f radial=%.9f ceiling=%.9f" % (r["known_paths"]["cone"]["cost"],
                                                      r["known_paths"]["radial"]["cost"],
                                                      r["known_paths"]["ceiling"]["cost"]), flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "floor_verify_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
