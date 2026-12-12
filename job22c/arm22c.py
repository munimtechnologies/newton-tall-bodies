#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 22c/22d: the zonoid-schedule family at M = 32 (continued) and M = 64 (PREREG-ARM22C.md).

Arm 22a (GRADE-ARM22A.md) reached J = 2.140241751807 at M = 32 directions on N = 40 steps with the pinned
optimiser (scipy 1.14.1 SLSQP), 4.66e-4 above the certified record 2.1397761, and was stopped by its deadline
after 977 iterations, not by convergence. This programme starts from that body:

  --stage m32c : continue the M = 32, N = 40 body until the deadline (arm 22c);
  --stage m64  : embed it in M = 64 (33 schedules plus the disk) and optimise until the deadline (arm 22d).

Geometry, exact drag, exact admissibility and the linear constraints are zonoid20.py of release v0.9.19; the
time-limited SLSQP driver, the repair and the description are arm22a.py of release v0.9.21 (both downloaded by
fetch22c.py with their sha256 checked). New here: a tracker that prints the best value every 25 iterations and
writes a checkpoint every 200, a quadrature check with four panels per kink gap at any M, the pin gate, and the
two stages. Every admissible schedule is a real convex body, so every J printed for one is an upper bound for the
infimum, up to the admissibility slack printed with it.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy

import arm22a as A
import zonoid20 as Z

M32_J = 2.1402417518072956     # arm 22a, results22a/stdout.txt SUMMARY best_J
# arm 7e certified record, upper end of the certified interval of push-s0 (results7e/certified_7e.json)
RECORD_7E = float("2.139776100165341130259666306825138992455879904")
RECORD_8 = Z.RECORD            # arm 8 certified record (the "record" of arms 20a and 22a)
TOL = A.TOL
PINS = {"numpy": "2.1.3", "scipy": "1.14.1"}


def load_m32(path):
    """The M = 32 body of an arm 22 results file: (M, mesh, slopes, J)."""
    with open(path) as f:
        R = json.load(f)
    b = R["measure"]["M32"]
    return int(b["M"]), np.array(b["mesh"], float), np.array(b["slopes"], float), float(b["J"])


class LoggingTracker(A.Tracker):
    """arm22a.Tracker that also prints the best admissible value every `every` iterations and writes the best
    admissible body to <checkpoint_dir>/checkpoint_<label>.json every `checkpoint_every` iterations."""
    every = 25
    checkpoint_every = 200
    checkpoint_dir = None
    label = "run"
    last = None

    def __init__(self, fam, e, shp, deadline):
        super().__init__(fam, e, shp, deadline)
        self.t0 = time.time()
        self.trajectory = []
        LoggingTracker.last = self

    def note(self):
        self.trajectory.append([int(self.n), time.time() - self.t0, float(self.best_J)])
        print("TRAJ %s it=%d seconds=%.0f best_J=%.12f" % (self.label, self.n, time.time() - self.t0, self.best_J),
              flush=True)

    def checkpoint(self):
        if self.checkpoint_dir is None or self.best_y is None:
            return
        try:
            path = os.path.join(self.checkpoint_dir, "checkpoint_%s.json" % self.label)
            with open(path + ".tmp", "w") as f:
                json.dump({"label": self.label, "iterations": int(self.n), "seconds": time.time() - self.t0,
                           "M": int(self.fam.M), "N": int(len(self.e) - 1), "J": float(self.best_J),
                           "slack": float(self.best_slack), "mesh": np.asarray(self.e, float).tolist(),
                           "slopes": np.asarray(self.best_y, float).reshape(self.shp).tolist()}, f)
            os.replace(path + ".tmp", path)
        except Exception as exc:  # reported, never hidden; a failed checkpoint must not stop the run
            print("CHECKPOINT failed %r" % (exc,), flush=True)

    def __call__(self, xk):
        try:
            super().__call__(xk)
        finally:
            if self.n % self.every == 0 or self.hit_deadline:
                self.note()
            if self.n % self.checkpoint_every == 0 or self.hit_deadline:
                self.checkpoint()


def quad_check(fam, e, Y):
    """|J(fine) - J|, the fine rule having four panels per gap between neighbouring kinks (pi / M) and 20
    Gauss-Legendre nodes per panel."""
    Y = np.asarray(Y, float).reshape(fam.C + 1, len(e) - 1)
    fine = Z.Family(fam.M, symmetric=fam.symmetric, panels_per_pi=4 * fam.M, gl=20)
    return abs(fine.J(Y, e) - fam.J(Y, e))


def describe(fam, e, Y, label):
    d = A.describe(fam, e, Y, label)
    d["below_7e_by"] = RECORD_7E - d["J"]
    d["below_M32_by"] = M32_J - d["J"]
    return d


def line(d):
    return A.line(d) + " below_7e=%.3e below_M32=%.3e" % (d["below_7e_by"], d["below_M32_by"])


def optimise(fam, e, Y0, deadline, label):
    """Time-limited SLSQP from Y0 with the logging tracker. Returns (Y_best, run record with trajectory)."""
    A.Tracker = LoggingTracker
    LoggingTracker.label = label
    y, _, rec = A.run_slsqp(fam, e, Y0, 20000, deadline, label)
    tr = LoggingTracker.last
    rec["trajectory"] = list(tr.trajectory) if tr is not None else []
    Yb = (y if y is not None else np.asarray(Y0, float).ravel()).reshape(np.asarray(Y0).shape)
    return Yb, rec


def finish(fam, e, Yb, Y_safe, label):
    d = describe(fam, e, Yb, label)
    yR, sR = A.repair(fam, e, Yb, Y_safe)
    if yR is not None:
        d["repaired_J"] = fam.J(yR.reshape(Yb.shape), e)
        d["repaired_slack"] = fam.admissibility(yR.reshape(Yb.shape), e)
        d["repair_blend"] = sR
    d["quad_check"] = quad_check(fam, e, Yb)
    print("STAGE %s %s repaired_J=%s repaired_slack=%s blend=%s quad=%.1e"
          % (label, line(d), d.get("repaired_J"), d.get("repaired_slack"), d.get("repair_blend"),
             d["quad_check"]), flush=True)
    return d


def run(stage, results_path, out_dir, budget_minutes, seed=22):
    t_start = time.time()
    end_time = t_start + budget_minutes * 60.0
    os.makedirs(out_dir, exist_ok=True)
    LoggingTracker.checkpoint_dir = out_dir
    rng = np.random.default_rng(seed)
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__}
    R = {"arm": "22c" if stage == "m32c" else "22d", "stage": stage, "record_7e": RECORD_7E, "record_8": RECORD_8,
         "M32_J": M32_J, "versions": versions, "budget_minutes": budget_minutes,
         "gates": {}, "measure": {}, "runs": [], "pred": {}}
    G, Mx = R["gates"], R["measure"]
    fname = os.path.join(out_dir, "arm22_%s_results.json" % stage)

    def save():
        R["seconds"] = time.time() - t_start
        with open(fname, "w") as f:
            json.dump(R, f, indent=1)

    def fail(name):
        G["all_pass"] = False
        save()
        print("GATE %s FAIL" % name)
        print("GATE all_pass False")
        return R

    print("VERSIONS python=%s numpy=%s scipy=%s" % (versions["python"], versions["numpy"], versions["scipy"]),
          flush=True)
    G["G0_pins"] = {"pass": bool(versions["numpy"] == PINS["numpy"] and versions["scipy"] == PINS["scipy"]),
                    "wanted": PINS}
    if not G["G0_pins"]["pass"]:
        return fail("G0_pins")

    # G1: the arm 22a M = 32 body is reproduced
    M, e, Y32, J_file = load_m32(results_path)
    fam32 = Z.Family(32)
    shape_ok = bool(M == 32 and Y32.shape == (fam32.C + 1, 40) and len(e) == 41)
    J32 = fam32.J(Y32, e) if shape_ok else math.nan
    s32 = fam32.admissibility(Y32, e) if shape_ok else -math.inf
    mesh_err = float(np.max(np.abs(e - Z.mesh(40)))) if len(e) == 41 else math.inf
    G["G1_reproduce"] = {"pass": bool(shape_ok and abs(J32 - M32_J) <= 1e-12 and abs(J_file - M32_J) <= 1e-15
                                      and s32 >= TOL and mesh_err <= 1e-15),
                         "J": J32, "J_file": J_file, "slack": s32, "mesh_err": mesh_err}
    print("CHECK G1 J=%.15f expected=%.15f slack=%.2e mesh_err=%.1e" % (J32, M32_J, s32, mesh_err), flush=True)
    save()
    if not G["G1_reproduce"]["pass"]:
        return fail("G1_reproduce")

    reported = []
    if stage == "m32c":
        YA, recA = optimise(fam32, e, Y32, end_time - 8 * 60.0, "M32_continue")
        R["runs"].append(recA)
        dA = finish(fam32, e, YA, Y32, "M32_continue")
        Mx["M32_continue"] = dA
        reported.append(dA)
        save()
        main_run, main_body = recA, dA
    else:
        fam64 = Z.Family(64)
        Y64 = fam64.embed_from(fam32, Y32)
        J64e = fam64.J(Y64, e)
        s64e = fam64.admissibility(Y64, e)
        gw = A.grad_check(fam64, e, Y64, rng)
        G["G2_embed"] = {"pass": bool(abs(J64e - J32) <= 1e-11 and s64e >= TOL), "J_embedded": J64e,
                         "J_M32": J32, "slack": s64e}
        G["G4_gradient_M64"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
        print("CHECK G2 embed J64=%.15f J32=%.15f slack=%.2e" % (J64e, J32, s64e), flush=True)
        print("CHECK G4 gradient M64 worst_abs_error=%.3e" % gw, flush=True)
        save()
        if not (G["G2_embed"]["pass"] and G["G4_gradient_M64"]["pass"]):
            return fail("G2_embed or G4_gradient_M64")
        # 45 minutes are kept back: the KKT residual (a non-negative least-squares problem with 1360 rows),
        # the repair and the checks come after the deadline and took under 3 minutes at M = 32.
        YB, recB = optimise(fam64, e, Y64, end_time - 45 * 60.0, "M64")
        R["runs"].append(recB)
        dB = finish(fam64, e, YB, Y64, "M64")
        Mx["M64"] = dB
        reported.append(dB)
        save()
        main_run, main_body = recB, dB

    # G3: every reported body admissible, two evaluations agree, angular quadrature converged
    ok3 = all(d["slack"] >= TOL and d["split_error"] <= 1e-9 and d["quad_check"] <= 1e-10 for d in reported)
    G["G3_reported"] = {"pass": bool(ok3), "count": len(reported)}
    G["all_pass"] = bool(all(v["pass"] for v in G.values() if isinstance(v, dict)))

    Jb = main_body["J"]
    P = R["pred"]
    P["F1_gates"] = G["all_pass"]
    if stage == "m32c":
        P["F2_M32_continue_gain_5e-5"] = bool(Jb <= M32_J - 5e-5)
    else:
        P["F3_M64_at_most_2.1400"] = bool(Jb <= 2.1400)
        P["F6_M64_800_iterations"] = bool(main_run.get("callback_iterations", 0) >= 800)
        gone = main_body.get("disk_gone_at")
        P["F7_disk_gone_by_0.51"] = bool(gone is not None and gone <= 0.51 + 1e-9)
    P["F4_below_7e_this_job"] = bool(Jb < RECORD_7E - 1e-7)
    P["F5_below_arm8_this_job"] = bool(Jb < RECORD_8 - 1e-7)
    if not G["all_pass"]:
        outcome = "gate failure"
    elif Jb < RECORD_7E - 1e-7:
        outcome = "record candidate"
    elif Jb <= RECORD_7E + 2e-4:
        outcome = "near record"
    elif Jb <= M32_J - 1e-4:
        outcome = "progress"
    else:
        outcome = "stall"
    R["summary"] = {"best_label": main_body["label"], "best_J": Jb, "below_7e_by": RECORD_7E - Jb,
                    "below_arm8_by": RECORD_8 - Jb, "below_M32_by": M32_J - Jb,
                    "iterations": main_run.get("callback_iterations"), "hit_deadline": main_run.get("hit_deadline"),
                    "kkt_residual": main_run.get("kkt_residual"), "outcome_this_job": outcome}
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % G["all_pass"])
    for d in reported:
        print("MEASURE %s %s" % (d["label"], line(d)))
    for k, v in P.items():
        print("PRED %s %s" % (k, "HELD" if v else "FAILED"))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("m32c", "m64"), required=True)
    ap.add_argument("--results", default="arm22_m32_results.json")
    ap.add_argument("--out", default="results-arm22c")
    ap.add_argument("--budget-minutes", type=float, default=420.0)
    args = ap.parse_args(argv)
    R = run(args.stage, args.results, args.out, args.budget_minutes)
    return 0 if R["gates"].get("all_pass") else 1


if __name__ == "__main__":
    sys.exit(main())
