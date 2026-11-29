#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 10 of newton-tall-bodies (COUPLED-BOUND.md): a lower bound for min J_inf that couples
neighbouring level sets of the height function.

For admissible u (concave on the unit disk D, 0 <= u <= 1, rescaled so that sup u = 1), with
A(t) = |{u > t}| and P(t) = Per{u > t}, COUPLED-BOUND.md proves for almost every t

    P(t) <= t (-A'(t)) + 2 A(t)                    (Minkowski: {u > s} contains (1 - s/t) D + (s/t){u > t})

and hence J_inf(u) >= int_0^1 (-A')^3 / min(U(A), t (-A') + 2 A)^2 dt, where U >= Pmax. It also proves
two constraints on the path A: D(t) = (sqrt(pi) - sqrt(A(t)))/t is nondecreasing (Brunn-Minkowski),
and A(t)/(1-t)^2 is nondecreasing (sup u = 1). This file computes a lower bound for the infimum of
the right-hand side over all such paths, by dynamic programming over a time grid and an area grid.

Rigour: costs are evaluated in IEEE double precision. COUPLED-BOUND.md (section "Rounding") shows that
the computed minimum is at most (1 + 1e-12) times the exact minimum of the same discrete problem,
and the reported bound is the computed value times (1 - 1e-9). Feasibility tests are loosened by a
relative slack of 1e-9, which can only lower the bound. This is a float computation with a proved
rounding margin, not interval arithmetic.

Usage: python coupled_bound.py --out-dir OUT [--quick]
Prints RUN ... lines and a SUMMARY line; writes OUT/coupled_results.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np

PI = math.pi
A_TOP = math.nextafter(math.pi, 4.0)   # the next double above float(pi); it exceeds the true pi
UP = 1.0 + 1e-12                       # upward nudge on perimeter upper bounds
SAFETY = 1e-9                          # reported bound = computed DP value * (1 - SAFETY)
SLACK = 1e-9                           # relative slack in feasibility tests (loosens them)
CAP = 3.3                              # every transition left out of the band costs >= CAP (> pi)
M_CAP = 4000                           # largest Bogosel family used; above it Pmax <= 2 pi
RECORD_HI = 2.139803452352976302338833548242770941146289757   # certified upper end (GRADE-RUN8.md)

GRIDS = [(50, 4000), (100, 8000), (200, 16000)]   # (time steps N, area cells M)
ABLATION_GRID = (100, 8000)


def elementary_closed_form() -> float:
    """S(Q)^3 of LOWER-BOUND.md, Corollary 1 (no coupling)."""
    return (1.5 * ((2 * PI) ** (1 / 3) - 4 ** (1 / 3)) + 2 * (2 * PI) ** (-2 / 3)) ** 3


# ---------------------------------------------------------------------------------------------
# perimeter upper bounds U(a) >= Pmax(a); both are nondecreasing in a
# ---------------------------------------------------------------------------------------------
def u_elem(a):
    """Lemma 2 of LOWER-BOUND.md, Pmax(a) <= min(4 + 2a, 2 pi), nudged up."""
    a = np.asarray(a, dtype=float)
    return np.minimum(4.0 + 2.0 * a, 2.0 * PI) * UP


def family(m: int, t: float):
    """Bogosel's family m (LOWER-BOUND.md, Lemma 3): area and perimeter at theta_1 = t."""
    th2 = (2 * PI - t) / (m - 1)
    return (0.5 * (math.sin(t) + (m - 1) * math.sin(th2)),
            2 * math.sin(t / 2) + 2 * (m - 1) * math.sin(th2 / 2))


def pmax_upper(a: float) -> float:
    """An upper bound for Pmax(a), assuming Bogosel's Theorem 6 (arXiv:2402.05648).

    We find a point of some family m whose (float) area is >= a (1 + 1e-12), so that its true area
    is >= a. Pmax is nondecreasing, so Pmax(a) <= its perimeter, which we return nudged up."""
    if a <= 0.0:
        return 4.0 * UP
    target = a * (1.0 + 1e-12)
    if family(M_CAP, 2 * PI / M_CAP)[0] < target:
        return 2 * PI * UP
    lo, hi = 2, M_CAP                      # invariant: family hi ends at area >= target
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if family(mid, 2 * PI / mid)[0] >= target:
            hi = mid
        else:
            lo = mid
    m = hi
    tl, th = 0.0, 2 * PI / m               # invariant: area(m, th) >= target
    for _ in range(200):
        tm = 0.5 * (tl + th)
        if family(m, tm)[0] >= target:
            th = tm
        else:
            tl = tm
    return min(family(m, th)[1] * UP, 2 * PI * UP)


def u_bogosel(a):
    a = np.asarray(a, dtype=float)
    vals = np.array([pmax_upper(float(x)) for x in a])
    return np.minimum(vals, u_elem(a))     # both are upper bounds, so is their minimum


U_KINDS = {"elem": u_elem, "bogosel": u_bogosel}


# ---------------------------------------------------------------------------------------------
# grids, edge costs and feasibility (scalar versions are the reference; tests compare)
# ---------------------------------------------------------------------------------------------
def area_grid(M: int) -> np.ndarray:
    a = np.arange(M + 1, dtype=float) * (A_TOP / M)
    a[-1] = A_TOP
    if not (a[-2] < PI):
        raise ValueError("area grid: a[M-1] must be below pi")
    return a


def time_grid(N: int) -> np.ndarray:
    t = np.arange(N + 1, dtype=float) / N
    t[-1] = 1.0
    return t


def lam(t, a, w, U, coupling=True):
    """The integrand w^3 / min(U, t w + 2 a)^2 (0 at w = 0)."""
    if w <= 0:
        return 0.0
    den = min(U, t * w + 2 * a) if coupling else U
    return w ** 3 / den ** 2


def edge_cost(t0, t1, aj, ajm1, ak, Uj, coupling=True):
    """Lower bound for the cost of cell [t0, t1] when A(t0) lies in (ajm1, aj] and A(t1) <= ak."""
    dt = t1 - t0
    drop = max(0.0, ajm1 - ak)
    if drop <= 0.0:
        return 0.0
    w = drop / dt
    den = min(Uj, t1 * w + 2 * aj) if coupling else Uj
    return dt * w ** 3 / den ** 2


def edge_feasible(t0, t1, aj, ajm1, ak, akm1, constraints=True):
    """Necessary conditions for A(t0) in (ajm1, aj] and A(t1) in (akm1, ak] (loosened by SLACK)."""
    if not constraints:
        return True
    if t0 > 0:
        sqpi = math.sqrt(PI)
        lhs = (sqpi - math.sqrt(aj)) / t0        # <= D(t0)
        rhs = (sqpi - math.sqrt(akm1)) / t1      # >= D(t1)
        if lhs > rhs + SLACK * (1.0 + abs(lhs) + abs(rhs)):
            return False
    r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
    if ak * (1.0 + SLACK) + SLACK < ajm1 * r2:   # A(t1) >= A(t0) r^2
        return False
    return True


def band_width(dt: float, h: float, M: int) -> int:
    """B such that every transition with j - k > B has true cost >= CAP (COUPLED-BOUND.md)."""
    umax = 2 * PI * UP
    need = (CAP * umax ** 2 * dt ** 2) ** (1.0 / 3.0)
    return min(M, int(math.ceil(need / h)) + 2)


# ---------------------------------------------------------------------------------------------
# the dynamic programme
# ---------------------------------------------------------------------------------------------
def dp(N: int, M: int, U_of_grid, coupling=True, constraints=True, keep_path=False):
    a = area_grid(M)
    h = A_TOP / M
    am1 = np.empty_like(a)
    am1[0] = 0.0
    am1[1:] = a[:-1]
    U = np.asarray(U_of_grid(a), dtype=float)
    sq = np.sqrt(a)
    sqm1 = np.sqrt(am1)
    sqpi = math.sqrt(PI)
    t = time_grid(N)
    V = np.full(M + 1, np.inf)
    V[M] = 0.0                                   # A(0) = pi lies in (a[M-1], a[M]]
    choice = np.zeros((N, M + 1), dtype=np.int32) if keep_path else None
    bands = []
    for i in range(N):
        t0, t1 = float(t[i]), float(t[i + 1])
        dt = t1 - t0
        B = band_width(dt, h, M)
        bands.append(B)
        r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
        best = np.full(M + 1, np.inf)
        arg = np.zeros(M + 1, dtype=np.int32)
        for d in range(B + 1):
            n = M + 1 - d
            aj, ajm1, Uj, Vj, sqj = a[d:], am1[d:], U[d:], V[d:], sq[d:]
            ak, sqk1 = a[:n], sqm1[:n]
            drop = np.maximum(0.0, ajm1 - ak)
            w = drop / dt
            if coupling:
                den = np.minimum(Uj, t1 * w + 2.0 * aj)
            else:
                den = Uj
            with np.errstate(divide="ignore", invalid="ignore"):
                cost = np.where(w > 0.0, dt * w ** 3 / den ** 2, 0.0)
            tot = Vj + cost
            if constraints:
                feas = ak * (1.0 + SLACK) + SLACK >= ajm1 * r2
                if t0 > 0:
                    lhs = (sqpi - sqj) / t0
                    rhs = (sqpi - sqk1) / t1
                    feas &= lhs <= rhs + SLACK * (1.0 + np.abs(lhs) + np.abs(rhs))
                tot = np.where(feas, tot, np.inf)
            upd = tot < best[:n]
            best[:n] = np.where(upd, tot, best[:n])
            if keep_path:
                arg[:n] = np.where(upd, np.arange(n) + d, arg[:n])
        V = np.minimum(best, CAP)                # transitions outside the band cost >= CAP
        if keep_path:
            choice[i] = arg
    value = float(V[0])
    out = {"N": N, "M": M, "coupling": coupling, "constraints": constraints,
           "dp_value": value, "bound_lo": min(value, CAP) * (1.0 - SAFETY),
           "hit_cap": bool(value >= CAP), "max_band": int(max(bands))}
    if keep_path:
        path = [0]
        for i in range(N - 1, -1, -1):
            path.append(int(choice[i][path[-1]]))
        path.reverse()                           # path[i] = area index at t_i
        out["path_t"] = [float(x) for x in t]
        out["path_a"] = [float(a[j]) for j in path]
    return out


def path_cost(N: int, M: int, U_of_grid, A_of_t, coupling=True, constraints=True):
    """Discrete cost and feasibility of the index path of an explicit area profile A(t)."""
    a = area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U_of_grid(a), dtype=float)
    t = time_grid(N)
    idx = [int(np.searchsorted(a, A_of_t(float(x)), side="left")) for x in t]
    total, feasible, bad = 0.0, True, []
    for i in range(N):
        j, k = idx[i], idx[i + 1]
        if k > j:
            feasible = False
            bad.append(i)
            continue
        if not edge_feasible(float(t[i]), float(t[i + 1]), a[j], am1[j], a[k], am1[k], constraints):
            feasible = False
            bad.append(i)
        total += edge_cost(float(t[i]), float(t[i + 1]), a[j], am1[j], a[k], U[j], coupling)
    return {"cost": total, "feasible": feasible, "infeasible_steps": bad[:10],
            "start_index": idx[0], "end_index": idx[-1]}


def cone_area(t):
    return PI * (1.0 - t) ** 2


def radial_area(t):
    return PI * (1.0 - t) ** 1.5


# ---------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--quick", action="store_true", help="small grids only (smoke test)")
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    T0 = time.time()
    grids = [(20, 1000), (40, 2000)] if args.quick else GRIDS
    abl = (40, 2000) if args.quick else ABLATION_GRID
    res = {"study": "newton-tall-bodies arm 10, pre-registered in COUPLED-BOUND.md",
           "constants": {"UP": UP, "SAFETY": SAFETY, "SLACK": SLACK, "CAP": CAP, "M_CAP": M_CAP,
                         "record_hi": RECORD_HI}, "runs": []}
    closed = elementary_closed_form()
    res["elementary_closed_form"] = closed

    def record(r, kind):
        r = dict(r)
        r["U"] = kind
        r["seconds"] = round(time.time() - t_start, 1)
        res["runs"].append(r)
        print("RUN", kind, r["N"], r["M"], "coupling=%s" % r["coupling"],
              "constraints=%s" % r["constraints"], "bound_lo=%.9f" % r["bound_lo"],
              "cap=%s" % r["hit_cap"], "s=%.1f" % r["seconds"], flush=True)
        _dump(args.out_dir, res)
        return r

    best = {}
    for (N, M) in grids:
        for kind in ("elem", "bogosel"):
            t_start = time.time()
            keep = (N, M) == grids[-1]
            r = record(dp(N, M, U_KINDS[kind], True, True, keep_path=keep), kind)
            if not r["hit_cap"]:
                best[kind] = max(best.get(kind, 0.0), r["bound_lo"])
    ablation = {}
    for kind, cpl, con in (("elem", False, False), ("elem", True, False), ("elem", False, True),
                           ("bogosel", False, False)):
        t_start = time.time()
        r = record(dp(abl[0], abl[1], U_KINDS[kind], cpl, con, keep_path=(not cpl and not con)), kind)
        ablation[f"{kind}_coupling={cpl}_constraints={con}"] = r["bound_lo"]

    checks = {}
    for kind in ("elem", "bogosel"):
        for name, prof, true_val in (("cone", cone_area, PI), ("radial", radial_area, 27 * PI / 32)):
            pc = path_cost(abl[0], abl[1], U_KINDS[kind], prof)
            checks[f"{name}_{kind}"] = {**pc, "true_J": true_val,
                                        "ok": bool(pc["feasible"] and pc["cost"] <= true_val + 1e-9)}
            print("PATH", name, kind, "cost=%.9f" % pc["cost"], "feasible=%s" % pc["feasible"],
                  "true_J=%.9f" % true_val, flush=True)
    res["path_checks"] = checks

    unc = ablation["elem_coupling=False_constraints=False"]
    reasons = []
    if not all(c["ok"] for c in checks.values()):
        reasons.append("a cone/radial path is infeasible or costs more than its true J")
    if not (0.80 <= unc <= closed + 1e-12):
        reasons.append("uncoupled elementary DP %.9f not in [0.80, closed form %.9f]" % (unc, closed))
    coupled = [r["bound_lo"] for r in res["runs"] if r["coupling"] and r["constraints"]]
    if any(v > RECORD_HI for v in coupled):
        reasons.append("a coupled bound exceeds the certified record body: contradiction")
    if any(r["hit_cap"] for r in res["runs"]):
        reasons.append("a run hit the cap")
    consistency = "ok" if not reasons else "fail: " + "; ".join(reasons)

    elem_runs = [r["bound_lo"] for r in res["runs"]
                 if r["U"] == "elem" and r["coupling"] and r["constraints"] and (r["N"], r["M"]) in grids]
    summary = {
        "consistency": consistency,
        "elem_coupled_best": best.get("elem"),
        "bogosel_coupled_best": best.get("bogosel"),
        "uncoupled_elem": unc,
        "uncoupled_bogosel": ablation["bogosel_coupling=False_constraints=False"],
        "coupling_only_elem": ablation["elem_coupling=True_constraints=False"],
        "constraints_only_elem": ablation["elem_coupling=False_constraints=True"],
        "elementary_closed_form": closed,
        "P10a_elem_gt_1.0": (best.get("elem") or 0) > 1.0,
        "P10b_bogosel_minus_elem_ge_0.05": ((best.get("bogosel") or 0) - (best.get("elem") or 0)) >= 0.05,
        "P10c_elem_increases_with_grid": all(x < y for x, y in zip(elem_runs, elem_runs[1:])),
        "P10d_bogosel_in_1.2_1.8": 1.2 <= (best.get("bogosel") or 0) <= 1.8,
    }
    res["summary"] = summary
    res["elapsed_s"] = round(time.time() - T0, 1)
    _dump(args.out_dir, res)
    print("SUMMARY " + json.dumps(summary), flush=True)


def _dump(out_dir, res):
    path = os.path.join(out_dir, "coupled_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    main()
