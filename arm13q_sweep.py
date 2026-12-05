#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13q (PREREG-ARM13Q.md): the adversary's best inradius profile on the two-dimensional optimum's own path.

Arm 13p (GRADE-ARM13P.md) charged the cheapest area path A*(t) of the coupled two-dimensional programme with
arm 13a3's sound inradius cell bound for four inradius profiles. The smallest gain over the two-dimensional charge
at N = 100 was 0.0183, from the profile 1 - t + t (1 - t) / 2, which lies BETWEEN the two others (1 - t gave 0.159,
1 - t^2 gave 0.154). The gain is therefore not monotone in the profile, and four profiles only bound the
adversary's minimum from above. This arm sweeps a fixed family of 20 concave profiles on the same path with the
same functions (arm13p_path.run_path, i.e. arm13a3_coupled.cell_bound_c with the main settings), keeps only the
admissible ones (concave, nonincreasing, >= 1 - t, rho(0) = 1, <= sqrt(A / pi)), and reports the smallest gain.

Profiles (each then capped at sqrt(A(t) / pi), as in arm 13p):
  qA   1 - t + A t (1 - t),          A = 0.0, 0.1, ..., 1.0   (q0.0 = arm 13p's c0, q0.5 = c05, q1.0 = c1)
  pP   1 - t^P,                      P = 1.25, 1.5, 1.75
  kB-T min(1 - B t, (1 - B T)(1 - t) / (1 - T)), (B, T) in {0.4, 0.55, 0.7} x {0.7, 0.85}

Nothing here is a floor. Each total is the charge a three-dimensional programme would put on one state path; the
minimum of such a programme is at most the smallest admissible one.

Usage: python arm13q_sweep.py OUT_DIR [quick]
"""
import json
import math
import os
import sys
import time

import arm13p_path as P

PI = math.pi
ALPHAS = tuple(round(0.1 * i, 1) for i in range(11))
POWERS = (1.25, 1.5, 1.75)
KINKS = ((0.4, 0.7), (0.4, 0.85), (0.55, 0.7), (0.55, 0.85), (0.7, 0.7), (0.7, 0.85))
# arm 13p inradius totals at N = 100 on Aelem (GRADE-ARM13P.md): gate R1
REF_100 = {"q0.0": 1.5864397842216906, "q0.5": 1.44596123032283, "q1.0": 1.581780916186469}
REF_TWO_D_100 = 1.4276494989459052
DEAD = 0.01
ADMIT_N = 400                      # grid on which admissibility is checked (finer than every run)


def names():
    out = ["q%.1f" % a for a in ALPHAS]
    out += ["p%s" % p for p in POWERS]
    out += ["k%s-%s" % (b, t) for b, t in KINKS]
    return out


def base_fn(name):
    """The uncapped profile of a name (see the module docstring)."""
    kind, rest = name[0], name[1:]
    if kind == "q":
        a = float(rest)
        return lambda t: 1.0 - t + a * t * (1.0 - t)
    if kind == "p":
        p = float(rest)
        return lambda t: 1.0 - t ** p
    if kind == "k":
        b, tau = (float(x) for x in rest.split("-"))
        if not (0.0 <= b <= 1.0 and 0.0 < tau < 1.0):
            raise ValueError(name)
        c = (1.0 - b * tau) / (1.0 - tau)
        return lambda t: min(1.0 - b * t, c * (1.0 - t))
    raise ValueError(name)


def profile(name, A_fn):
    """The profile capped at sqrt(A / pi) (the same cap expression as arm13p_path.rho_fn)."""
    f = base_fn(name)

    def r(t):
        return min(f(t), math.sqrt(max(A_fn(t), 0.0) / PI))
    return r


def admissibility(r_fn, A_fn, n=ADMIT_N):
    """Checks on the grid k / n: concave (second differences <= 1e-12), nonincreasing, >= 1 - t, rho(0) = 1,
    pi rho^2 <= A."""
    ts = [k / float(n) for k in range(n + 1)]
    v = [r_fn(t) for t in ts]
    conc = max(v[k - 1] - 2.0 * v[k] + v[k + 1] for k in range(1, n))
    mono = all(v[k + 1] <= v[k] + 1e-15 for k in range(n))
    above = min(v[k] - (1.0 - ts[k]) for k in range(n + 1))
    area = max(PI * v[k] * v[k] - A_fn(ts[k]) for k in range(n + 1))
    ok = bool(conc <= 1e-12 and mono and above >= -1e-12 and v[0] == 1.0 and area <= 1e-12)
    return {"concavity_defect": conc, "monotone": mono, "min_above_line": above, "max_area_excess": area,
            "rho0": v[0], "ok": ok}


def run_one(name, A_fn, N, keep_cells=False):
    r_fn = profile(name, A_fn)
    r = P.run_path(A_fn, r_fn, N, P.MAIN)
    if not keep_cells:
        r.pop("cells")
    r["profile"] = name
    return r


def line(tag, r):
    return ("RUN %s profile=%s N=%d inradius=%.12f two_d=%.12f combined=%.12f gain=%.9f wins=%d/%d seconds=%.0f"
            % (tag, r["profile"], r["N"], r["inradius"], r["two_d"], r["combined"], r["gain"],
               r["cells_inradius_wins"], r["N"], r["seconds"]))


def summarise(res, quick):
    sweep = res["sweep"]
    adm = res["admissible"]
    out = {"quick": quick}
    ok_names = [n for n in sweep if adm.get(n, {}).get("ok")]
    out["admissible"] = ok_names
    out["inadmissible"] = [n for n in sweep if n not in ok_names]
    out["gain_100"] = {n: sweep[n]["gain"] for n in sweep}
    if quick:
        return out
    gates = {}
    for n, ref in REF_100.items():
        if n in sweep:
            tol = 1e-9 if n != "q1.0" else 1e-6     # q1.0 is 1 - t + t (1 - t), arm 13p wrote 1 - t^2
            gates["R1_%s_reproduces_arm13p" % n] = abs(sweep[n]["inradius"] - ref) <= tol
    if sweep:
        gates["R1_two_d_reproduces_arm13p"] = all(abs(sweep[n]["two_d"] - REF_TWO_D_100) <= 1e-12 for n in sweep)
        gates["R2_all_finite"] = all(sweep[n]["all_finite"] for n in sweep)
    out["gates"] = gates
    out["gates_ok"] = bool(gates) and all(gates.values())
    if ok_names:
        g, best = min((sweep[n]["gain"], n) for n in ok_names)
        out["Gq_100"], out["Gq_100_profile"] = g, best
        out["outcome"] = "dead" if g < DEAD else "capped"
        out["lowest3"] = [n for _, n in sorted((sweep[n]["gain"], n) for n in ok_names)[:3]]
    trend = res.get("trend", {})
    out["trend_gain"] = {n: {str(N): trend[n][str(N)]["gain"] for N in (50, 100, 200) if str(N) in trend[n]}
                         for n in trend}
    out["abog_gain"] = {k: v["gain"] for k, v in res.get("abog", {}).items()}
    preds = {}
    if "Gq_100" in out:
        preds["Q1_Gq_100_below_0_015"] = out["Gq_100"] < 0.015
        preds["Q2_dead"] = out["Gq_100"] < DEAD
        best = out["Gq_100_profile"]
        preds["Q4_minimiser_is_q0.3_to_q0.7"] = best in ("q0.3", "q0.4", "q0.5", "q0.6", "q0.7")
        tb = out["trend_gain"].get(best, {})
        if "100" in tb and "200" in tb:
            preds["Q3_minimiser_gain_falls_100_to_200"] = tb["200"] < tb["100"]
    out["predictions"] = preds
    return out


def main(argv):
    if len(argv) < 2:
        print("usage: arm13q_sweep.py OUT_DIR [quick]")
        return 2
    out_dir = argv[1]
    quick = len(argv) > 2 and argv[2] == "quick"
    os.makedirs(out_dir, exist_ok=True)
    T0 = time.time()
    paths = {}
    meta = {}
    for name, key in (("Aelem", P.KEY_ELEM), ("Abog", P.KEY_BOG)):
        ts, As, dpv = P.load_path(key)
        paths[name] = P.table_fn(ts, As)
        meta[name] = {"key": key, "dp_value": dpv}
    A = paths["Aelem"]
    res = {"study": "newton-tall-bodies arm 13q, pre-registered in PREREG-ARM13Q.md",
           "constants": {"main": P.MAIN, "ADMIT_N": ADMIT_N, "DEAD": DEAD, "REF_100": REF_100},
           "paths": meta, "admissible": {}, "sweep": {}, "trend": {}, "abog": {}}
    todo = ["q0.0", "q0.5", "q1.0"] if quick else names()
    N1 = 8 if quick else 100
    for n in todo:
        res["admissible"][n] = admissibility(profile(n, A), A, 40 if quick else ADMIT_N)
    for n in todo:                                   # stage 1: every profile at N = 100
        r = run_one(n, A, N1)
        r["admissible"] = res["admissible"][n]["ok"]
        res["sweep"][n] = r
        print(line("S" + n, r) + " admissible=%s concavity_defect=%.2e"
              % (r["admissible"], res["admissible"][n]["concavity_defect"]), flush=True)
        res["summary"] = summarise(res, quick)
        _dump(out_dir, res)
    if not quick:
        low = res["summary"].get("lowest3", [])
        for n in low:                                # stage 2: the three lowest admissible at N = 50 and 200
            res["trend"][n] = {"100": {"gain": res["sweep"][n]["gain"], "inradius": res["sweep"][n]["inradius"],
                                       "two_d": res["sweep"][n]["two_d"]}}
            for N in (50, 200):
                r = run_one(n, A, N, keep_cells=(N == 200 and n == low[0]))
                res["trend"][n][str(N)] = r
                print(line("T" + n, r), flush=True)
                res["summary"] = summarise(res, quick)
                _dump(out_dir, res)
        if low:                                      # stage 3: the minimiser on the Bogosel path
            best = low[0]
            B = paths["Abog"]
            res["admissible_abog"] = admissibility(profile(best, B), B)
            for N in (100, 200):
                r = run_one(best, B, N)
                res["abog"]["%s_N%d" % (best, N)] = r
                print(line("B" + best, r) + " admissible=%s" % res["admissible_abog"]["ok"], flush=True)
                res["summary"] = summarise(res, quick)
                _dump(out_dir, res)
    res["summary"] = summarise(res, quick)
    res["elapsed_s"] = round(time.time() - T0, 1)
    _dump(out_dir, res)
    print("SUMMARY " + json.dumps(res["summary"], sort_keys=True, default=str), flush=True)
    if quick:
        return 0
    return 0 if res["summary"].get("gates_ok") else 3


def _dump(out_dir, res):
    path = os.path.join(out_dir, "arm13q_results.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
