#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10b of newton-tall-bodies (PREREG-COUPLED-FINE.md): the published coupled floor on finer area grids.

The theorem is unchanged: COUPLED-BOUND.md, Theorem 2 and Lemma 6 (the floor 1.417 published on
2026-12-01). Only the grid changes. PREREG-COUPLED-FINE.md explains why the area grid, not the time
grid, should hold most of the remaining loss: every step of the programme charges the lower drop bound
a_(j-1) - a_k, so along any index path the drops add up to about pi - N h instead of pi.

`dp_fast` computes exactly the minimum that `coupled_bound.dp` computes (same grids, same feasibility
tests evaluated with the same floating-point expressions, same cell charge up to the order of a few
correctly rounded operations), but faster, so that area grids of 32,000 and 64,000 cells fit in a
compete job:
  * w**3 and den**2 are formed by multiplication (no pow);
  * the per-step parts of the feasibility tests are computed once per step, not once per band offset;
  * source states whose value is already at the cap are skipped (they cannot lead below the cap);
  * the cap is 1.75 instead of 3.3 (PREREG-COUPLED-FINE.md, section "Cap"): every value of this
    programme is at most pi/2 (NOTE-ARM10-CEILING.md), so a cap above pi/2 never binds, and a run that
    hits it fails its gate anyway.
The tests (test_coupled_fine.py) check dp_fast against coupled_bound.dp and against the brute-force
reference of test_coupled_bound.py in all eight settings.

Usage: python coupled_fine.py OUT_DIR A|B|quick
Prints CHECK, RUN and SUMMARY lines; writes OUT_DIR/coupled_fine_results.json after every run.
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
CAP_FINE = 1.75                       # > pi/2 + 0.17; see PREREG-COUPLED-FINE.md, "Cap"
SAFETY = cb.SAFETY                    # reported bound = computed value * (1 - 1e-9), as in arm 10
SLACK = cb.SLACK
PUBLISHED_200_16000 = 1.4179085187920013   # bound_lo, Bogosel, grid (200, 16000), compete newton-coupled-v1
PUBLISHED_100_8000 = 1.403805482           # bound_lo, Bogosel, grid (100, 8000), printed to 9 decimals

PLANS = {
    # (perimeter bound, time steps N, area cells M), run in this order (cheapest first)
    "A": [("bogosel", 200, 16000), ("bogosel", 100, 32000), ("bogosel", 200, 32000),
          ("bogosel", 400, 32000), ("elem", 200, 32000), ("bogosel", 200, 64000)],
    "B": [("bogosel", 100, 8000), ("bogosel", 100, 64000), ("bogosel", 400, 64000),
          ("elem", 200, 64000)],
    "quick": [("bogosel", 20, 1000), ("elem", 20, 2000), ("bogosel", 40, 2000)],
}


def band_width(dt: float, h: float, M: int, cap: float = CAP_FINE) -> int:
    """B such that every transition with j - k > B costs at least cap on its own.

    Out of the band d >= B + 1, the drop lower bound a_(j-1) - a_(j-d) is about (d - 1) h >= B h >= need + 2 h,
    and the denominator is at most U <= 2 pi UP, so the cell charge is at least dt (need/dt)^3/(2 pi UP)^2 = cap."""
    umax = 2 * PI * cb.UP
    need = (cap * umax ** 2 * dt ** 2) ** (1.0 / 3.0)
    return min(M, int(math.ceil(need / h)) + 2)


def dp_fast(N, M, U, coupling=True, constraints=True, cap=CAP_FINE, keep_path=False):
    """Minimum of Lemma 6's finite problem (COUPLED-BOUND.md) on the uniform grids of coupled_bound.

    U: array of perimeter upper bounds on coupled_bound.area_grid(M). Returns a dict; with keep_path the
    cheapest index path (path[i] = area index at t_i) is recovered from int16 band offsets."""
    a = cb.area_grid(M)
    U = np.asarray(U, dtype=float)
    if U.shape != a.shape:
        raise ValueError("U must be given on area_grid(M)")
    h = cb.A_TOP / M
    am1 = np.empty_like(a)
    am1[0] = 0.0
    am1[1:] = a[:-1]
    two_a = 2.0 * a
    sqpi = math.sqrt(PI)
    sq = np.sqrt(a)
    sqm1 = np.sqrt(am1)
    akS = a * (1.0 + SLACK) + SLACK            # left side of the area test, indexed by k
    t = cb.time_grid(N)
    V = np.full(M + 1, np.inf)
    V[M] = 0.0                                 # A(0) = pi lies in (a[M-1], a[M]]
    choice = np.zeros((N, M + 1), dtype=np.int16) if keep_path else None
    bands = []
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt = t1 - t0
        B = band_width(dt, h, M, cap)
        if keep_path and B > 32767:
            raise ValueError("band too wide for int16 back-pointers")
        bands.append(B)
        r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
        ar2 = am1 * r2                         # right side of the area test, indexed by j
        use_d = constraints and t0 > 0
        if use_d:
            lhs = (sqpi - sq) / t0             # <= D(t0), indexed by j
            rhs = (sqpi - sqm1) / t1           # >= D(t1), indexed by k
            c1 = 1.0 + np.abs(lhs)
            absr = np.abs(rhs)
        active = V < cap
        jlo = int(np.argmax(active)) if bool(active.any()) else M + 1
        best = np.full(M + 1, np.inf)
        arg = np.zeros(M + 1, dtype=np.int16) if keep_path else None
        for d in range(B + 1):
            s = max(d, jlo)                    # smallest source index used at this offset
            if s > M:
                break
            k0 = s - d
            n = M + 1 - s
            ks = slice(k0, k0 + n)
            if d == 0:
                tot = V[s:].copy()             # drop lower bound max(0, a_(j-1) - a_j) = 0: no charge
            else:
                w = (am1[s:] - a[ks]) / dt     # >= 0: a_(j-1) >= a_(j-d) on a nondecreasing grid
                if coupling:
                    den = np.minimum(U[s:], t1 * w + two_a[s:])
                else:
                    den = U[s:]
                tot = V[s:] + (dt * (w * w * w)) / (den * den)
            if constraints:
                feas = akS[ks] >= ar2[s:]
                if use_d:
                    feas &= lhs[s:] <= rhs[ks] + SLACK * (c1[s:] + absr[ks])
                tot[~feas] = np.inf
            bv = best[ks]                      # a view into best
            if keep_path:
                upd = tot < bv
                bv[upd] = tot[upd]
                av = arg[ks]
                av[upd] = d
            else:
                np.minimum(bv, tot, out=bv)
        V = np.minimum(best, cap)              # transitions outside the band cost >= cap
        if keep_path:
            choice[i] = arg
    value = float(V[0])
    out = {"N": N, "M": M, "coupling": coupling, "constraints": constraints, "cap": cap,
           "dp_value": value, "bound_lo": min(value, cap) * (1.0 - SAFETY),
           "hit_cap": bool(value >= cap), "max_band": int(max(bands))}
    if keep_path:
        path = [0]
        for i in range(N - 1, -1, -1):
            k = path[-1]
            path.append(k + int(choice[i][k]))
        path.reverse()
        out["path_idx"] = path
    return out


def recompute_path(N, M, U, path, coupling=True, constraints=True):
    """Cost and feasibility of an index path with coupled_bound's scalar reference functions."""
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
    """The path A = pi (1 - t) of NOTE-ARM10-CEILING.md (relaxation cost pi/2)."""
    return PI * (1.0 - t)


def run_one(kind, N, M, ucache):
    a = cb.area_grid(M)
    key = (kind, M)
    t_u = time.time()
    if key not in ucache:
        ucache[key] = np.asarray(cb.U_KINDS[kind](a), dtype=float)
    U = ucache[key]
    u_seconds = time.time() - t_u
    t0 = time.time()
    r = dp_fast(N, M, U, keep_path=True)
    seconds = time.time() - t0
    value = r["dp_value"]
    path = r.pop("path_idx")
    rec = recompute_path(N, M, U, path)
    u_of_grid = lambda arr: U                  # path_cost evaluates U on the same area_grid(M)
    known = {}
    for name, prof in (("cone", cb.cone_area), ("radial", cb.radial_area), ("ceiling", ceiling_area)):
        pc = cb.path_cost(N, M, u_of_grid, prof)
        known[name] = {"cost": pc["cost"], "feasible": pc["feasible"]}
    rel = abs(rec["cost"] - value) / max(1.0, abs(value))
    checks = {
        "path_recomputed_matches": bool(rel <= 1e-12),
        "path_feasible": bool(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"]),
        "known_paths_feasible": all(v["feasible"] for v in known.values()),
        "below_known_paths": all(value <= v["cost"] + 1e-12 for v in known.values()),
        "cone_radial_below_truth": bool(known["cone"]["cost"] <= PI + 1e-9
                                        and known["radial"]["cost"] <= 27 * PI / 32 + 1e-9),
        "ceiling_S1": bool(value <= PI / 2 + 1e-9),
        "below_record": bool(value < cb.RECORD_HI),
        "no_cap": not r["hit_cap"],
    }
    r.update({"U": kind, "seconds": round(seconds, 1), "u_seconds": round(u_seconds, 1),
              "path_recomputed": rec["cost"], "path_rel_diff": rel, "path_bad_steps": rec["bad_steps"],
              "known_paths": known, "checks": checks, "ok": all(checks.values()),
              "area_rounding_Nh": N * cb.A_TOP / M})
    t = cb.time_grid(N)
    stride = max(1, N // 100)
    r["path_t"] = [float(t[i]) for i in range(0, N + 1, stride)]
    r["path_a"] = [float(a[path[i]]) for i in range(0, N + 1, stride)]
    return r


def summarise(res, plan):
    runs = res["runs"]
    val = {(r["U"], r["N"], r["M"]): r["bound_lo"] for r in runs}
    reasons = [("%s %d %d: %s" % (r["U"], r["N"], r["M"],
                                  ",".join(k for k, v in r["checks"].items() if not v)))
               for r in runs if not r["ok"]]
    repro = None
    if ("bogosel", 200, 16000) in val:
        repro = abs(val[("bogosel", 200, 16000)] - PUBLISHED_200_16000) <= 1e-10
    elif ("bogosel", 100, 8000) in val:
        repro = abs(val[("bogosel", 100, 8000)] - PUBLISHED_100_8000) <= 6e-10
    if repro is False:
        reasons.append("reproduction of the published grid failed")
    bog = [v for (k, _, _), v in val.items() if k == "bogosel"]
    elem = [v for (k, _, _), v in val.items() if k == "elem"]

    def diff(x, y):
        return None if (x not in val or y not in val) else val[x] - val[y]

    d1 = diff(("bogosel", 200, 32000), ("bogosel", 200, 16000))
    d2 = diff(("bogosel", 400, 32000), ("bogosel", 200, 16000))
    d6 = diff(("bogosel", 200, 64000), ("bogosel", 100, 64000))
    best_b = max(bog) if bog else None
    best_e = max(elem) if elem else None
    return {
        "plan": plan,
        "gates": "ok" if not reasons else "fail: " + "; ".join(reasons),
        "reproduction_ok": repro,
        "bogosel_best": best_b,
        "elem_best": best_e,
        "values": {"%s_%d_%d" % k: v for k, v in val.items()},
        "PF1_200x32000_minus_200x16000_ge_0.005": None if d1 is None else d1 >= 0.005,
        "PF2_400x32000_minus_200x16000_in_0.003_0.012": None if d2 is None else 0.003 <= d2 <= 0.012,
        "PF3_bogosel_best_ge_1.430_this_plan": None if best_b is None else best_b >= 1.430,
        "PF4_bogosel_best_ge_1.440_this_plan": None if best_b is None else best_b >= 1.440,
        "PF5_elem_200x64000_ge_1.420": (None if ("elem", 200, 64000) not in val
                                        else val[("elem", 200, 64000)] >= 1.420),
        "PF6_200x64000_ge_100x64000": None if d6 is None else d6 >= 0.0,
    }


def main(argv):
    if len(argv) < 3 or argv[2] not in PLANS:
        print("usage: coupled_fine.py OUT_DIR %s" % "|".join(PLANS))
        return 2
    out_dir, plan = argv[1], argv[2]
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    res = {"study": "newton-tall-bodies arm 10b, pre-registered in PREREG-COUPLED-FINE.md",
           "theorem": "COUPLED-BOUND.md Theorem 2 and Lemma 6 (unchanged)",
           "constants": {"CAP_FINE": CAP_FINE, "SAFETY": SAFETY, "SLACK": SLACK, "UP": cb.UP,
                         "record_hi": cb.RECORD_HI}, "plan": plan, "runs": []}
    ucache = {}
    for kind, N, M in PLANS[plan]:
        r = run_one(kind, N, M, ucache)
        res["runs"].append(r)
        print("RUN", kind, N, M, "bound_lo=%.9f" % r["bound_lo"], "dp=%.15f" % r["dp_value"],
              "ok=%s" % r["ok"], "band=%d" % r["max_band"], "Nh=%.5f" % r["area_rounding_Nh"],
              "s=%.1f" % r["seconds"], flush=True)
        print("CHECK", kind, N, M, json.dumps(r["checks"]), "rel=%.2e" % r["path_rel_diff"],
              "cone=%.9f radial=%.9f ceiling=%.9f" % (r["known_paths"]["cone"]["cost"],
                                                      r["known_paths"]["radial"]["cost"],
                                                      r["known_paths"]["ceiling"]["cost"]), flush=True)
        res["summary"] = summarise(res, plan)
        res["elapsed_s"] = round(time.time() - T0, 1)
        _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"]), flush=True)
    return 0 if res["summary"]["gates"] == "ok" else 1


def _dump(out_dir, res):
    path = os.path.join(out_dir, "coupled_fine_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
