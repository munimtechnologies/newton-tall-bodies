#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 22e: the zonoid-schedule family at M = 64 with a working-set SLSQP and resumable checkpoints
(PREREG-ARM22E.md).

Arm 22c (GRADE-ARM22C.md) converged the M = 32, N = 40 body to J = 2.140226909025, 1.86e-6 above the best
published body (Lokutsievskiy-Zelikin). Arm 22d (GRADE-ARM22D.md) ran M = 64 with the full set of 11,647 linear
inequality rows; SLSQP took 74 to 745 s per iteration and the container was lost before a body was saved.

New here, on top of zonoid20.py (v0.9.19) and arm22a.py (v0.9.21), both unchanged:

- ws_slsqp: the same scipy SLSQP (ftol 1e-12), but in rounds. Each round passes only the working set: rows whose
  slack is below TAU at the round's start body, plus every row ever added. After a round, every row whose slack
  at the round's end point or at the best admissible body is below TAU joins the set, and the next round starts
  from the best admissible body. The set only grows, so in the worst case it becomes the full set (arm 22d's
  problem). Stop: SLSQP converged in a round that added no row (a KKT point of the working set whose other rows
  all have slack >= TAU, hence of the full problem), or two rounds in a row with no gain and no new row, or the
  deadline.
- Soundness does not depend on the working set: a body is kept only if the exact admissibility check of
  zonoid20 (exact minimum over theta, not the linear rows) gives slack >= -1e-8, as in arms 20a to 22d.
- The best admissible body is written every 10 iterations (when it has improved) to a checkpoint in the job's
  persistent data volume. A later version of the job with the same data key resumes from it.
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

M32C_J = 2.140226909024852     # arm 22c, results22c/stdout.txt SUMMARY best_J
LZ = 2.140225047120            # Lokutsievskiy-Zelikin, best published body
# arm 7f certified record, upper end of the certified interval (results7f/certified_7f.json)
RECORD_7F = float("2.139766050955856505142850671363823709770100705")
TOL = A.TOL                    # -1e-8, exact admissibility tolerance of arms 20a to 22d
PINS = {"numpy": "2.1.3", "scipy": "1.14.1"}
TAU = 5e-3                     # working-set threshold on the slack of a linear row
ROUND_ITERS = 300              # SLSQP iterations per round at most
CKPT_NAME = "checkpoint_M64.json"


def check_pins(versions):
    return bool(versions.get("numpy") == PINS["numpy"] and versions.get("scipy") == PINS["scipy"])


def select_rows(s, W, tau):
    """The old working-set mask W plus every row whose slack s is below tau (violated rows included)."""
    return np.asarray(W, bool) | (np.asarray(s, float) < tau)


def load_body(path, key="M32_continue"):
    """(M, mesh, slopes, J) of a body in an arm 22 results file."""
    with open(path) as f:
        R = json.load(f)
    b = R["measure"][key]
    return int(b["M"]), np.array(b["mesh"], float), np.array(b["slopes"], float), float(b["J"])


def write_checkpoint(path, fam, e, Y, J, slack, iterations, label="M64"):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump({"arm": "22e", "label": label, "M": int(fam.M), "N": int(len(e) - 1), "J": float(J),
                   "slack": float(slack), "iterations": int(iterations), "written_unix": time.time(),
                   "mesh": np.asarray(e, float).tolist(), "slopes": np.asarray(Y, float).tolist()}, f)
    os.replace(tmp, path)


def load_checkpoint(path, fam, e):
    """(Y, info) for a checkpoint that matches fam and the mesh e, reproduces its J to 1e-12 and is admissible;
    (None, info) otherwise. info says why."""
    info = {"path": path}
    try:
        with open(path) as f:
            ck = json.load(f)
        Y = np.array(ck["slopes"], float)
        me = np.array(ck["mesh"], float)
    except Exception as exc:  # reported, never hidden
        info["error"] = repr(exc)
        return None, info
    info.update({"M": ck.get("M"), "N": ck.get("N"), "J_file": ck.get("J"), "iterations": ck.get("iterations")})
    if int(ck.get("M", -1)) != fam.M or Y.shape != (fam.C + 1, len(e) - 1) or me.shape != e.shape:
        info["error"] = "shape or M does not match"
        return None, info
    mesh_err = float(np.max(np.abs(me - e)))
    J = fam.J(Y, e)
    s = fam.admissibility(Y, e)
    info.update({"mesh_err": mesh_err, "J": J, "slack": s})
    if not (mesh_err <= 1e-15 and abs(J - float(ck["J"])) <= 1e-12 and s >= TOL and math.isfinite(J)):
        info["error"] = "mesh, value or admissibility check failed"
        return None, info
    return Y, info


class Tracker22e(A.Tracker):
    """arm22a.Tracker (best exactly admissible iterate, deadline) that also logs every `every` iterations and then
    writes the best body to ckpt_path if it improved since the last write."""
    every = 10
    ckpt_path = None
    label = "M64"

    def __init__(self, fam, e, shp, deadline):
        super().__init__(fam, e, shp, deadline)
        self.t0 = time.time()
        self.trajectory = []
        self.saved_J = math.inf
        self.ckpt_errors = 0

    def save_checkpoint(self):
        if self.ckpt_path is None or self.best_y is None or not (self.best_J < self.saved_J):
            return False
        try:
            write_checkpoint(self.ckpt_path, self.fam, self.e, self.best_y.reshape(self.shp), self.best_J,
                             self.best_slack, self.n, self.label)
            self.saved_J = self.best_J
            return True
        except Exception as exc:  # reported, never hidden; a failed checkpoint must not stop the run
            self.ckpt_errors += 1
            print("CHECKPOINT failed %r" % (exc,), flush=True)
            return False

    def __call__(self, xk):
        try:
            super().__call__(xk)
        finally:
            if self.n % self.every == 0 or self.hit_deadline:
                self.trajectory.append([int(self.n), time.time() - self.t0, float(self.best_J)])
                print("TRAJ %s it=%d seconds=%.0f best_J=%.12f" % (self.label, self.n, time.time() - self.t0,
                                                                   self.best_J), flush=True)
                self.save_checkpoint()


def ws_slsqp(fam, e, Y0, deadline, tr, tau=TAU, round_iters=ROUND_ITERS, on_round=None):
    """Working-set SLSQP from Y0 (see the module docstring). The tracker tr keeps the best exactly admissible
    body and stops at its own deadline. Returns a record with the rounds and the stop reason."""
    from scipy.optimize import minimize
    N = len(e) - 1
    shp = (fam.C + 1, N)
    Gm, cvec, E, rhs = fam.constraints(e)

    def fg(x):
        J, g = fam.J_grad(x.reshape(shp), e)
        return J, g.ravel()

    y = np.asarray(Y0, float).ravel().copy()
    tr.offer(y)
    W = select_rows(Gm @ y + cvec, np.zeros(Gm.shape[0], bool), tau)
    out = {"rows_total": int(Gm.shape[0]), "n_variables": int(Gm.shape[1]), "tau": tau,
           "round_iters": int(round_iters), "rounds": [], "stop": None}
    stalls = 0
    while True:
        if time.time() >= deadline or tr.hit_deadline:
            out["stop"] = "deadline"
            break
        idx = np.flatnonzero(W)
        Gw, cw = Gm[idx], cvec[idx]
        cons = [{"type": "eq", "fun": lambda x: E @ x - rhs, "jac": lambda x: E}]
        if len(idx):
            cons.insert(0, {"type": "ineq", "fun": lambda x, Gw=Gw, cw=cw: Gw @ x + cw, "jac": lambda x, Gw=Gw: Gw})
        J_before = tr.best_J
        n_before = tr.n
        t0 = time.time()
        rec = {"round": len(out["rounds"]) + 1, "rows": int(len(idx)), "J_start": float(fam.J(y.reshape(shp), e))}
        x_end = None
        try:
            res = minimize(fg, y, jac=True, method="SLSQP", constraints=cons, callback=tr,
                           options={"maxiter": int(round_iters), "ftol": 1e-12})
            x_end = np.asarray(res.x, float)
            rec.update({"status": int(res.status), "message": str(res.message)})
            tr.offer(x_end)
        except Exception as exc:  # StopIteration at the deadline, or any failure: reported, never hidden
            rec["stopped"] = repr(exc)
        its = tr.n - n_before
        secs = time.time() - t0
        gain = (J_before - tr.best_J) if (math.isfinite(J_before) and math.isfinite(tr.best_J)) else None
        probe = x_end if x_end is not None else (tr.best_y if tr.best_y is not None else y)
        s_end = Gm @ probe + cvec
        new = (s_end < tau) & ~W
        if tr.best_y is not None:
            new |= ((Gm @ tr.best_y + cvec) < tau) & ~W
        W |= new
        rec.update({"iterations": int(its), "seconds": secs, "seconds_per_iteration": secs / max(1, its),
                    "J_best": float(tr.best_J), "gain": gain, "rows_added": int(new.sum()),
                    "min_full_slack_end": float(np.min(s_end))})
        out["rounds"].append(rec)
        print("ROUND %d rows=%d/%d iterations=%d s_per_it=%.1f status=%s J_best=%.12f gain=%s added=%d "
              "min_full_slack_end=%.2e" % (rec["round"], rec["rows"], out["rows_total"], its,
                                           rec["seconds_per_iteration"], rec.get("status", rec.get("stopped")),
                                           tr.best_J, gain, rec["rows_added"], rec["min_full_slack_end"]),
              flush=True)
        tr.save_checkpoint()
        if on_round is not None:
            on_round(out)
        if tr.hit_deadline or time.time() >= deadline:
            out["stop"] = "deadline"
            break
        if rec.get("status") == 0 and rec["rows_added"] == 0:
            out["stop"] = "converged"
            break
        if (gain is None or gain < 1e-13) and rec["rows_added"] == 0:
            stalls += 1
            if stalls >= 2:
                out["stop"] = "stalled"
                break
        else:
            stalls = 0
        if tr.best_y is not None:
            y = tr.best_y.copy()
    out["rows_final"] = int(W.sum())
    out["iterations"] = int(tr.n)
    return out


def outcome_of(J, all_pass):
    if not all_pass:
        return "gate failure"
    if J < RECORD_7F - 1e-7:
        return "record candidate"
    if J < LZ - 1e-7:
        return "below LZ"
    if J <= M32C_J - 1e-5:
        return "progress"
    return "stall"


def quad_check(fam, e, Y):
    Y = np.asarray(Y, float).reshape(fam.C + 1, len(e) - 1)
    fine = Z.Family(fam.M, symmetric=fam.symmetric, panels_per_pi=4 * fam.M, gl=20)
    return abs(fine.J(Y, e) - fam.J(Y, e))


def ckpt_dir_usable(d):
    try:
        os.makedirs(d, exist_ok=True)
        probe = os.path.join(d, ".write-test")
        with open(probe, "w") as f:
            f.write("ok")
        os.remove(probe)
        return True
    except Exception as exc:  # reported, never hidden
        print("CHECKPOINT dir %s not usable: %r" % (d, exc), flush=True)
        return False


def run(results_path, out_dir, ckpt_dir, budget_minutes, reserve_minutes=50.0, seed=22, tau=TAU,
        round_iters=ROUND_ITERS):
    t_start = time.time()
    end_time = t_start + budget_minutes * 60.0
    os.makedirs(out_dir, exist_ok=True)
    if not (ckpt_dir and ckpt_dir_usable(ckpt_dir)):
        ckpt_dir = out_dir
    ckpt = os.path.join(ckpt_dir, CKPT_NAME)
    rng = np.random.default_rng(seed)
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__}
    R = {"arm": "22e", "M32C_J": M32C_J, "LZ": LZ, "record_7f": RECORD_7F, "versions": versions,
         "budget_minutes": budget_minutes, "reserve_minutes": reserve_minutes, "tau": tau,
         "round_iters": round_iters, "checkpoint": ckpt, "gates": {}, "measure": {}, "pred": {}}
    G = R["gates"]
    fname = os.path.join(out_dir, "arm22e_results.json")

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
    G["G0_pins"] = {"pass": check_pins(versions), "wanted": PINS}
    if not G["G0_pins"]["pass"]:
        return fail("G0_pins")

    # G1: the converged arm 22c body is reproduced
    M, e, Y32, J_file = load_body(results_path)
    fam32 = Z.Family(32)
    shape_ok = bool(M == 32 and Y32.shape == (fam32.C + 1, 40) and len(e) == 41)
    J32 = fam32.J(Y32, e) if shape_ok else math.nan
    s32 = fam32.admissibility(Y32, e) if shape_ok else -math.inf
    mesh_err = float(np.max(np.abs(e - Z.mesh(40)))) if len(e) == 41 else math.inf
    G["G1_reproduce"] = {"pass": bool(shape_ok and abs(J32 - M32C_J) <= 1e-12 and abs(J_file - M32C_J) <= 1e-15
                                      and s32 >= TOL and mesh_err <= 1e-15),
                         "J": J32, "J_file": J_file, "slack": s32, "mesh_err": mesh_err}
    print("CHECK G1 J=%.15f expected=%.15f slack=%.2e mesh_err=%.1e" % (J32, M32C_J, s32, mesh_err), flush=True)
    if not G["G1_reproduce"]["pass"]:
        return fail("G1_reproduce")

    # G2, G4: embedding into M = 64 and the gradient there
    fam = Z.Family(64)
    Y64 = fam.embed_from(fam32, Y32)
    J64e = fam.J(Y64, e)
    s64e = fam.admissibility(Y64, e)
    gw = A.grad_check(fam, e, Y64, rng)
    G["G2_embed"] = {"pass": bool(abs(J64e - J32) <= 1e-11 and s64e >= TOL), "J_embedded": J64e, "slack": s64e}
    G["G4_gradient_M64"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
    print("CHECK G2 embed J64=%.15f J32=%.15f slack=%.2e" % (J64e, J32, s64e), flush=True)
    print("CHECK G4 gradient M64 worst_abs_error=%.3e" % gw, flush=True)
    save()
    if not (G["G2_embed"]["pass"] and G["G4_gradient_M64"]["pass"]):
        return fail("G2_embed or G4_gradient_M64")

    # G5 (only when a checkpoint exists): resume from it
    start, start_label = Y64, "embedded"
    if os.path.exists(ckpt):
        Yc, info = load_checkpoint(ckpt, fam, e)
        G["G5_resume"] = {"pass": Yc is not None, "info": info}
        print("RESUME checkpoint=%s pass=%s J=%s iterations=%s error=%s"
              % (ckpt, Yc is not None, info.get("J"), info.get("iterations"), info.get("error")), flush=True)
        if Yc is not None and info["J"] < J64e:
            start, start_label = Yc, "checkpoint"
    R["start"] = {"label": start_label, "J": fam.J(start, e), "slack": fam.admissibility(start, e)}
    save()

    shp = (fam.C + 1, len(e) - 1)
    Tracker22e.ckpt_path = ckpt
    tr = Tracker22e(fam, e, shp, end_time - reserve_minutes * 60.0)

    def on_round(ws):
        R["ws"] = ws
        R["trajectory"] = list(tr.trajectory)
        save()

    ws = ws_slsqp(fam, e, start, end_time - reserve_minutes * 60.0, tr, tau=tau, round_iters=round_iters,
                  on_round=on_round)
    R["ws"] = ws
    R["trajectory"] = list(tr.trajectory)
    R["checkpoint_errors"] = tr.ckpt_errors
    Yb = (tr.best_y if tr.best_y is not None else np.asarray(start, float).ravel()).reshape(shp)
    try:  # the final body is always in the output folder as well
        write_checkpoint(os.path.join(out_dir, "body_M64.json"), fam, e, Yb, fam.J(Yb, e),
                         fam.admissibility(Yb, e), tr.n)
    except Exception as exc:  # reported, never hidden
        print("BODY write failed %r" % (exc,), flush=True)
    d = A.describe(fam, e, Yb, "M64")
    d["below_LZ_by"] = LZ - d["J"]
    d["below_7f_by"] = RECORD_7F - d["J"]
    d["below_M32c_by"] = M32C_J - d["J"]
    yR, sR = A.repair(fam, e, Yb, start)
    if yR is not None:
        d["repaired_J"] = fam.J(yR.reshape(shp), e)
        d["repaired_slack"] = fam.admissibility(yR.reshape(shp), e)
        d["repair_blend"] = sR
    d["quad_check"] = quad_check(fam, e, Yb)
    R["measure"]["M64"] = d
    save()
    print("STAGE M64 " + A.line(d) + " below_LZ=%.3e below_7f=%.3e below_M32c=%.3e quad=%.1e"
          % (d["below_LZ_by"], d["below_7f_by"], d["below_M32c_by"], d["quad_check"]), flush=True)

    G["G3_reported"] = {"pass": bool(d["slack"] >= TOL and d["split_error"] <= 1e-9 and d["quad_check"] <= 1e-10)}
    G["all_pass"] = bool(all(v["pass"] for v in G.values() if isinstance(v, dict)))

    # KKT residual on the full constraint set (after everything else is saved)
    if time.time() < end_time - 5 * 60.0:
        Gm, cvec, E, rhs = fam.constraints(e)
        g = fam.J_grad(Yb, e)[1].ravel()
        R["kkt_residual"] = Z.kkt_residual(g, Gm, cvec, E, Yb.ravel())
    else:
        R["kkt_residual"] = "skipped: time"

    Jb = d["J"]
    rounds = ws["rounds"]
    its = max(1, sum(r["iterations"] for r in rounds))
    secs = sum(r["seconds"] for r in rounds)
    P = R["pred"]
    P["H1_gates"] = G["all_pass"]
    P["H2_first_round_rows_at_most_half"] = bool(rounds and rounds[0]["rows"] <= 0.5 * ws["rows_total"])
    P["H3_mean_seconds_per_iteration_at_most_30"] = bool(rounds and secs / its <= 30.0)
    P["H4_below_LZ"] = bool(Jb < LZ - 1e-7)
    P["H5_at_most_2.1400"] = bool(Jb <= 2.1400)
    P["H6_converged"] = bool(ws["stop"] == "converged")
    P["H7_below_7f"] = bool(Jb < RECORD_7F - 1e-7)
    outcome = outcome_of(Jb, G["all_pass"])
    R["summary"] = {"best_J": Jb, "start": start_label, "below_LZ_by": LZ - Jb, "below_7f_by": RECORD_7F - Jb,
                    "below_M32c_by": M32C_J - Jb, "iterations": tr.n, "rounds": len(rounds), "stop": ws["stop"],
                    "rows_first": rounds[0]["rows"] if rounds else None, "rows_final": ws.get("rows_final"),
                    "rows_total": ws["rows_total"], "mean_seconds_per_iteration": secs / its,
                    "kkt_residual": R["kkt_residual"], "outcome_this_job": outcome}
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % G["all_pass"])
    print("MEASURE M64 J=%.12f below_LZ=%.3e below_7f=%.3e below_M32c=%.3e l=%.6f disk_gone_at=%s"
          % (Jb, LZ - Jb, RECORD_7F - Jb, M32C_J - Jb, d["l"], d["disk_gone_at"]))
    for k, v in P.items():
        print("PRED %s %s" % (k, "HELD" if v else "FAILED"))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="arm22_m32c_results.json")
    ap.add_argument("--out", default="results-arm22e")
    ap.add_argument("--ckpt-dir", default="")
    ap.add_argument("--budget-minutes", type=float, default=660.0)
    ap.add_argument("--reserve-minutes", type=float, default=50.0)
    args = ap.parse_args(argv)
    R = run(args.results, args.out, args.ckpt_dir, args.budget_minutes, args.reserve_minutes)
    return 0 if R["gates"].get("all_pass") else 1


if __name__ == "__main__":
    sys.exit(main())
