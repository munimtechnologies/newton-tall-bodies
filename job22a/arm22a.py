#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 22a/22b: do zonoid-schedule bodies go below the certified record? (PREREG-ARM22A.md)

Arm 20a (GRADE-ARM20A.md) found J = 2.140864098 with M = 16 directions on N = 40 steps, 1.06e-3 above the
certified record 2.13980345, with gains per doubling of M of 2.02e-3, 1.36e-3, 0.95e-3 and an unconverged last
stage. This programme continues from that body:

  --stage m32 : (A) continue the M = 16, N = 40 body; (B) embed it in M = 32 and optimise.
  --stage n80 : (C) refine the M = 16 body to N = 80 steps and optimise.

The geometry, exact drag, exact admissibility check and linear constraints are zonoid20.py of release v0.9.19
(downloaded by fetch22a.py with its sha256 checked). New here: a time-limited SLSQP driver that keeps the best
admissible iterate seen at any iteration, a feasibility repair by blending with an admissible body, and the
reporting. Every admissible schedule is a real convex body, so every J printed for one is an upper bound for
the infimum, up to the admissibility slack printed with it.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

import zonoid20 as Z

PI = math.pi
RECORD = Z.RECORD
M16_J = 2.140864098102403      # arm 20a, measure.M16.best.J (copied from results20a/stdout.txt SUMMARY)
TOL = -1e-8                    # admissibility tolerance of arm 20a
TOL_REPAIR = -1e-12


def load_body(path, key="M16"):
    with open(path) as f:
        R = json.load(f)
    b = R["measure"][key]["best"]
    return int(b["M"]), np.array(b["mesh"], float), np.array(b["slopes"], float), float(b["J"])


class Tracker:
    """SLSQP callback: keeps the best admissible iterate and stops at the deadline."""

    def __init__(self, fam, e, shp, deadline):
        self.fam, self.e, self.shp, self.deadline = fam, e, shp, deadline
        self.best_J = math.inf
        self.best_y = None
        self.best_slack = None
        self.n = 0
        self.hit_deadline = False

    def offer(self, y):
        y = np.array(y, float, copy=True)
        J = self.fam.J(y.reshape(self.shp), self.e)
        if math.isfinite(J) and J < self.best_J:
            s = self.fam.admissibility(y.reshape(self.shp), self.e)
            if s >= TOL:
                self.best_J, self.best_y, self.best_slack = J, y, s

    def __call__(self, xk):
        self.n += 1
        self.offer(np.asarray(getattr(xk, "x", xk), float))
        if time.time() > self.deadline:
            self.hit_deadline = True
            raise StopIteration


def run_slsqp(fam, e, y0, maxiter, deadline, label):
    """Time-limited SLSQP from y0. Returns (best admissible y, its J, record)."""
    from scipy.optimize import minimize
    N = len(e) - 1
    shp = (fam.C + 1, N)
    Gm, cvec, E, rhs = fam.constraints(e)
    cons = [{"type": "ineq", "fun": lambda y: Gm @ y + cvec, "jac": lambda y: Gm},
            {"type": "eq", "fun": lambda y: E @ y - rhs, "jac": lambda y: E}]

    def fg(y):
        J, g = fam.J_grad(y.reshape(shp), e)
        return J, g.ravel()

    y0 = np.asarray(y0, float).ravel()
    tr = Tracker(fam, e, shp, deadline)
    tr.offer(y0)
    J0 = fam.J(y0.reshape(shp), e)
    rec = {"label": label, "J_start": J0, "start_slack": fam.admissibility(y0.reshape(shp), e),
           "n_variables": int(Gm.shape[1]), "n_constraints": int(Gm.shape[0])}
    t0 = time.time()
    try:
        res = minimize(fg, y0, jac=True, method="SLSQP", constraints=cons, callback=tr,
                       options={"maxiter": int(maxiter), "ftol": 1e-12})
        rec.update({"status": int(res.status), "message": str(res.message), "nit": int(getattr(res, "nit", -1))})
        tr.offer(np.asarray(res.x, float))
    except Exception as exc:  # StopIteration at the deadline, or any failure: reported, never hidden
        rec["stopped"] = repr(exc)
    rec.update({"callback_iterations": tr.n, "hit_deadline": tr.hit_deadline, "seconds": time.time() - t0,
                "J_best": tr.best_J, "slack_best": tr.best_slack})
    if tr.best_y is not None:
        g = fam.J_grad(tr.best_y.reshape(shp), e)[1].ravel()
        rec["kkt_residual"] = Z.kkt_residual(g, Gm, cvec, E, tr.best_y)
    print("RUN %s J_start=%.9f J=%.12f slack=%s iterations=%d deadline=%s seconds=%.0f status=%s"
          % (label, J0, tr.best_J, tr.best_slack, tr.n, tr.hit_deadline, rec["seconds"],
             rec.get("status", rec.get("stopped"))), flush=True)
    return tr.best_y, tr.best_J, rec


def repair(fam, e, y, y_safe, target=TOL_REPAIR, steps=50):
    """Smallest blend (1 - s) y + s y_safe (bisection on s) whose exact admissibility slack is >= target. The
    set {slack >= target} is convex, so the admissible s form an interval containing 1 when y_safe is in it.
    Returns (y_repaired, s) or (None, None) if y_safe itself is not admissible to target."""
    shp = (fam.C + 1, len(e) - 1)
    y = np.asarray(y, float).ravel()
    y_safe = np.asarray(y_safe, float).ravel()
    if fam.admissibility(y.reshape(shp), e) >= target:
        return y.copy(), 0.0
    if fam.admissibility(y_safe.reshape(shp), e) < target:
        return None, None
    lo, hi = 0.0, 1.0
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if fam.admissibility(((1.0 - mid) * y + mid * y_safe).reshape(shp), e) >= target:
            hi = mid
        else:
            lo = mid
    return (1.0 - hi) * y + hi * y_safe, hi


def describe(fam, e, Y, label):
    Y = np.asarray(Y, float).reshape(fam.C + 1, len(e) - 1)
    dt = np.diff(e)
    J = fam.J(Y, e)
    T1, T2 = fam.split(Y, e)
    end = np.cumsum(Y * dt[None, :], axis=1)
    idx = np.where(end[0] >= 1.0 - 1e-9)[0]
    return {"label": label, "M": fam.M, "N": len(e) - 1, "J": J, "T1": T1, "T2": T2,
            "split_error": abs(T1 + T2 - J), "slack": fam.admissibility(Y, e), "l": float(end[1, -1]),
            "accel_0": fam.accel(Y, 0.0), "accel_45": fam.accel(Y, PI / 4), "accel_90": fam.accel(Y, PI / 2),
            "disk_gone_at": float(e[1 + idx[0]]) if len(idx) else None,
            "below_record_by": RECORD - J, "below_M16_by": M16_J - J,
            "mesh": e.tolist(), "slopes": Y.tolist()}


def grad_check(fam, e, Y, rng, k=30):
    g = fam.J_grad(Y, e)[1].ravel()
    y = Y.ravel()
    worst = 0.0
    for i in rng.choice(len(y), size=min(k, len(y)), replace=False):
        d = np.zeros(len(y))
        d[i] = 1e-6
        fd = (fam.J((y + d).reshape(Y.shape), e) - fam.J((y - d).reshape(Y.shape), e)) / 2e-6
        worst = max(worst, abs(fd - g[i]))
    return worst


def quad_check(fam, e, Y):
    """J with at least four panels between neighbouring kinks and 20 Gauss-Legendre nodes per panel (the
    default is one panel of 10 nodes per gap of pi/M for M >= 8)."""
    fine = Z.Family(fam.M, symmetric=fam.symmetric, panels_per_pi=128, gl=20)
    return abs(fine.J(np.asarray(Y, float).reshape(fam.C + 1, len(e) - 1), e) - fam.J(Y.reshape(fam.C + 1, -1), e))


def line(d):
    return ("J=%.12f below_record=%.3e below_M16=%.3e l=%.6f T1=%.6f T2=%.6f accel(0,45,90)=%.3f,%.3f,%.3f "
            "disk_gone_at=%s slack=%.2e split_err=%.1e"
            % (d["J"], d["below_record_by"], d["below_M16_by"], d["l"], d["T1"], d["T2"],
               d["accel_0"] or -1, d["accel_45"] or -1, d["accel_90"] or -1, d["disk_gone_at"], d["slack"],
               d["split_error"]))


def run(stage, results_path, out_dir, budget_minutes, seed=22):
    t_start = time.time()
    end_time = t_start + budget_minutes * 60.0
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    R = {"arm": "22a" if stage == "m32" else "22b", "stage": stage, "record": RECORD, "M16_J": M16_J,
         "gates": {}, "measure": {}, "runs": [], "pred": {}}
    G, Mx = R["gates"], R["measure"]
    fname = os.path.join(out_dir, "arm22_%s_results.json" % stage)

    def save():
        R["seconds"] = time.time() - t_start
        with open(fname, "w") as f:
            json.dump(R, f, indent=1)

    # G1: the arm 20a body is reproduced
    M, e, Y16, J_file = load_body(results_path, "M16")
    fam16 = Z.Family(16)
    J16 = fam16.J(Y16, e) if M == 16 else math.nan
    s16 = fam16.admissibility(Y16, e) if M == 16 else -math.inf
    mesh_err = float(np.max(np.abs(e - Z.mesh(40)))) if len(e) == 41 else math.inf
    G["G1_reproduce"] = {"pass": bool(M == 16 and abs(J16 - M16_J) <= 1e-12 and abs(J_file - M16_J) <= 1e-15
                                      and s16 >= TOL and mesh_err <= 1e-15),
                         "J": J16, "J_file": J_file, "slack": s16, "mesh_err": mesh_err}
    print("CHECK G1 J=%.15f expected=%.15f slack=%.2e mesh_err=%.1e" % (J16, M16_J, s16, mesh_err), flush=True)
    save()
    if not G["G1_reproduce"]["pass"]:
        G["all_pass"] = False
        save()
        print("GATE G1_reproduce FAIL")
        print("GATE all_pass False")
        return R

    reported = []
    if stage == "m32":
        # (A) continue M = 16 on N = 40
        yA, JA, recA = run_slsqp(fam16, e, Y16, 1000, t_start + 0.25 * budget_minutes * 60.0, "M16_continue")
        R["runs"].append(recA)
        YA = (yA if yA is not None else Y16.ravel()).reshape(Y16.shape)
        dA = describe(fam16, e, YA, "M16_continue")
        Mx["M16_continue"] = dA
        reported.append((fam16, e, dA))
        print("STAGE M16_continue " + line(dA), flush=True)
        save()
        # (B) embed in M = 32
        fam32 = Z.Family(32)
        Y32 = fam32.embed_from(fam16, YA)
        J32e = fam32.J(Y32, e)
        s32e = fam32.admissibility(Y32, e)
        gw = grad_check(fam32, e, Y32, rng)
        G["G2_embed"] = {"pass": bool(abs(J32e - dA["J"]) <= 1e-11 and s32e >= TOL), "J_embedded": J32e,
                         "J_M16": dA["J"], "slack": s32e}
        G["G4_gradient_M32"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
        print("CHECK G2 embed J32=%.15f J16=%.15f slack=%.2e" % (J32e, dA["J"], s32e), flush=True)
        print("CHECK G4 gradient M32 worst_abs_error=%.3e" % gw, flush=True)
        save()
        yB, JB, recB = run_slsqp(fam32, e, Y32, 3000, end_time - 6 * 60.0, "M32")
        R["runs"].append(recB)
        YB = (yB if yB is not None else Y32.ravel()).reshape(Y32.shape)
        dB = describe(fam32, e, YB, "M32")
        yR, sR = repair(fam32, e, YB, Y32)
        if yR is not None:
            dB["repaired_J"] = fam32.J(yR.reshape(Y32.shape), e)
            dB["repaired_slack"] = fam32.admissibility(yR.reshape(Y32.shape), e)
            dB["repair_blend"] = sR
        dB["quad_check"] = quad_check(fam32, e, YB)
        Mx["M32"] = dB
        reported.append((fam32, e, dB))
        print("STAGE M32 " + line(dB) + " repaired_J=%s repaired_slack=%s blend=%s quad=%.1e"
              % (dB.get("repaired_J"), dB.get("repaired_slack"), dB.get("repair_blend"), dB["quad_check"]),
              flush=True)
        save()
    else:
        # (C) refine M = 16 to N = 80
        e2 = Z.mesh(80)
        Y2 = Z.refine(Y16)
        J2 = fam16.J(Y2, e2)
        s2 = fam16.admissibility(Y2, e2)
        gw = grad_check(fam16, e2, Y2, rng)
        G["G2_refine"] = {"pass": bool(abs(J2 - J16) <= 1e-11 and s2 >= TOL), "J_refined": J2, "J_M16": J16,
                          "slack": s2}
        G["G4_gradient_N80"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
        print("CHECK G2 refine J80=%.15f J40=%.15f slack=%.2e" % (J2, J16, s2), flush=True)
        print("CHECK G4 gradient N80 worst_abs_error=%.3e" % gw, flush=True)
        save()
        yC, JC, recC = run_slsqp(fam16, e2, Y2, 3000, end_time - 6 * 60.0, "M16_N80")
        R["runs"].append(recC)
        YC = (yC if yC is not None else Y2.ravel()).reshape(Y2.shape)
        dC = describe(fam16, e2, YC, "M16_N80")
        yR, sR = repair(fam16, e2, YC, Y2)
        if yR is not None:
            dC["repaired_J"] = fam16.J(yR.reshape(Y2.shape), e2)
            dC["repaired_slack"] = fam16.admissibility(yR.reshape(Y2.shape), e2)
            dC["repair_blend"] = sR
        dC["quad_check"] = quad_check(fam16, e2, YC)
        Mx["M16_N80"] = dC
        reported.append((fam16, e2, dC))
        print("STAGE M16_N80 " + line(dC) + " repaired_J=%s repaired_slack=%s blend=%s quad=%.1e"
              % (dC.get("repaired_J"), dC.get("repaired_slack"), dC.get("repair_blend"), dC["quad_check"]),
              flush=True)
        save()

    # G3: every reported body admissible, two evaluations agree, angular quadrature converged
    ok3 = all(d["slack"] >= TOL and d["split_error"] <= 1e-9 for _, _, d in reported)
    ok3 = ok3 and all(d.get("quad_check", 0.0) <= 1e-10 for _, _, d in reported)
    G["G3_reported"] = {"pass": bool(ok3), "count": len(reported)}
    G["all_pass"] = bool(all(v["pass"] for v in G.values() if isinstance(v, dict)))

    best = min((d for _, _, d in reported), key=lambda d: d["J"])
    Jb = best["J"]
    P = R["pred"]
    P["E1_gates"] = G["all_pass"]
    if stage == "m32":
        P["E2_M16_continue_gain_1e-4"] = bool(Mx["M16_continue"]["J"] <= M16_J - 1e-4)
        P["E3_M32_at_most_2.1403"] = bool(Mx["M32"]["J"] <= 2.1403)
        P["E6_anatomy_towards_record"] = bool(Mx["M32"]["l"] < 0.5227302561953248
                                             and (Mx["M32"]["accel_0"] or 0.0) > 7.680834756167795)
    else:
        P["E5_N80_gain_1e-4"] = bool(Mx["M16_N80"]["J"] <= M16_J - 1e-4)
    P["E4_below_record_this_job"] = bool(Jb < RECORD - 1e-7)
    if not G["all_pass"]:
        outcome = "gate failure"
    elif Jb < RECORD - 1e-7:
        outcome = "record candidate"
    elif Jb <= RECORD + 5e-4:
        outcome = "near record"
    elif Jb <= M16_J - 1e-4:
        outcome = "progress"
    else:
        outcome = "stall"
    R["summary"] = {"best_label": best["label"], "best_J": Jb, "below_record_by": RECORD - Jb,
                    "below_M16_by": M16_J - Jb, "outcome_this_job": outcome}
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % G["all_pass"])
    for _, _, d in reported:
        print("MEASURE %s %s" % (d["label"], line(d)))
    for k, v in P.items():
        print("PRED %s %s" % (k, "HELD" if v else "FAILED"))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("m32", "n80"), required=True)
    ap.add_argument("--results", default="arm20a_results.json")
    ap.add_argument("--out", default="results-arm22")
    ap.add_argument("--budget-minutes", type=float, default=270.0)
    args = ap.parse_args(argv)
    R = run(args.stage, args.results, args.out, args.budget_minutes)
    return 0 if R["gates"].get("all_pass") else 1


if __name__ == "__main__":
    sys.exit(main())
