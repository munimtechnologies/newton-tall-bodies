#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 22f: the zonoid-schedule family at M = 64 with a trust-region SQP that uses the exact Hessian
(PREREG-ARM22F.md).

Why: arm 22e (working-set SLSQP) took 63.5 s per iteration at M = 64 (1,360 variables, 11,647 linear rows) and
needed ~80 iterations for a gain of 1.6e-4; SLSQP's quasi-Newton matrix has to learn 1,360 curvature directions one
iteration at a time. The objective J of this family is a quartic polynomial of the slopes (zonoid20.Family._state is
linear in Y and J_grad cubes linear maps of Y), so its exact Hessian is cheap to get to ~1e-10 by central
differences of the analytic gradient. A Newton-type SQP should then need tens of iterations, not thousands.

Method (all new code is in this file; zonoid20.py v0.9.19 and arm22a.py v0.9.21 are used unchanged):

- Hessian: column i = (grad(y + h e_i) - grad(y - h e_i)) / 2h, h = 1e-5, then symmetrised. Since grad is a cubic
  polynomial the only error is h^2/6 times a constant third derivative plus rounding. Gate G6 checks u'Hu against a
  Richardson second difference of J along random directions (exact for a quartic up to rounding).
- Convex model: eigenvalues of H below floor = 1e-8 * max|eigenvalue| are raised to the floor (the count of raised
  eigenvalues and the smallest eigenvalue are logged every iteration).
- Step: min g.d + d'Bd/2 subject to E d = rhs - E y, the linear rows Gm (y + d) + c >= 0 and |d|_inf <= delta,
  solved by Clarabel (interior point). Only rows with slack <= ||row||_1 * delta are passed: every other row keeps
  slack >= slack - ||row||_1 |d|_inf > 0 for any d in the box, so the filter is exact, not a heuristic.
- Acceptance: rho = actual / predicted reduction >= 0.1, every linear row >= -1e-10 and the exact admissibility of
  zonoid20 >= -1e-8 (the tolerance of arms 20a to 22e). Standard radius update (x2 if rho > 0.75 at the boundary,
  /4 on rejection or rho < 0.25).
- Stop: |predicted reduction| < 1e-13 (converged), radius < 1e-12 (stalled), or the deadline.
- The tracker of arm 22e (copied below) keeps the best exactly admissible body and writes a checkpoint after every
  iteration that improved it; a later -vN with the same data key resumes from it (gate G5).
"""
import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")      # the job has 2 CPUs, as arm 22e-v1 had

import argparse
import json
import math
import sys
import time

import numpy as np
import scipy
from scipy import sparse

import arm22a as A
import zonoid20 as Z

M32C_J = 2.140226909024852     # arm 22c, results22c/stdout.txt SUMMARY best_J (start body, embedded into M = 64)
LZ = 2.140225047120            # Lokutsievskiy-Zelikin, best published body
# arm 7g certified record, upper end of the certified interval (results7g, GRADE-ARM7G.md)
RECORD_7G = float("2.139763595825732861487521343861112201474726674")
# equal-start control: arm 22e-v1 (working-set SLSQP, same start body, Blade, 2 CPUs), its stdout TRAJ lines
TRAJ_22E_IT10 = (652.0, 2.140143535937)
TRAJ_22E_IT80 = (5077.0, 2.140065113552)
TOL = A.TOL                    # -1e-8 exact admissibility tolerance
LIN_TOL = -1e-10               # linear rows of an accepted step
PINS = {"numpy": "2.1.3", "scipy": "1.14.1", "clarabel": "0.11.1"}
CKPT_NAME = "checkpoint_M64_sqp.json"
H_STEP = 1e-5
FTOL = 1e-13
DELTA0 = 1e-2
DELTA_MAX = 0.25
DELTA_MIN = 1e-12
QP_SETTINGS = (("verbose", False), ("max_iter", 300), ("tol_gap_abs", 1e-11), ("tol_gap_rel", 1e-11),
               ("tol_feas", 1e-11), ("tol_ktratio", 1e-9))


def clarabel_version():
    try:
        from importlib.metadata import version
        return version("clarabel")
    except Exception as exc:  # reported, never hidden
        return "missing: %r" % (exc,)


def check_pins(versions):
    return bool(all(versions.get(k) == w for k, w in PINS.items()))


# ---------------------------------------------------------------- copied from arm22e.py (PREREG-ARM22E.md)
def load_body(path, key="M32_continue"):
    """(M, mesh, slopes, J) of a body in an arm 22 results file."""
    with open(path) as f:
        R = json.load(f)
    b = R["measure"][key]
    return int(b["M"]), np.array(b["mesh"], float), np.array(b["slopes"], float), float(b["J"])


def write_checkpoint(path, fam, e, Y, J, slack, iterations, label="M64"):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump({"arm": "22f", "label": label, "M": int(fam.M), "N": int(len(e) - 1), "J": float(J),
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


class Tracker22f(A.Tracker):
    """arm22a.Tracker (best exactly admissible iterate, deadline) that logs every `every` calls and then writes
    the best body to ckpt_path if it improved since the last write (arm22e.Tracker22e, every = 1 here)."""
    every = 1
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


# ---------------------------------------------------------------- new in arm 22f
def fg(fam, e, y, shp):
    J, g = fam.J_grad(np.asarray(y, float).reshape(shp), e)
    return float(J), np.asarray(g, float).ravel()


def hessian_fd(fam, e, y, h=H_STEP):
    """(symmetrised Hessian, max asymmetry before symmetrising) by central differences of the analytic gradient."""
    y = np.asarray(y, float).ravel()
    n = len(y)
    shp = (fam.C + 1, len(e) - 1)
    H = np.empty((n, n))
    yp = y.copy()
    for i in range(n):
        yi = yp[i]
        yp[i] = yi + h
        gp = fg(fam, e, yp, shp)[1]
        yp[i] = yi - h
        gm = fg(fam, e, yp, shp)[1]
        yp[i] = yi
        H[:, i] = (gp - gm) / (2.0 * h)
    asym = float(np.max(np.abs(H - H.T))) if n else 0.0
    return 0.5 * (H + H.T), asym


def hessian_check(fam, e, y, H, rng, k=3, t=1e-2):
    """Worst relative gap between u'Hu and the Richardson second difference of J along k random unit directions
    (exact for a quartic polynomial up to rounding)."""
    y = np.asarray(y, float).ravel()
    shp = (fam.C + 1, len(e) - 1)
    J0 = fam.J(y.reshape(shp), e)

    def sd(u, tt):
        return (fam.J((y + tt * u).reshape(shp), e) - 2.0 * J0 + fam.J((y - tt * u).reshape(shp), e)) / tt ** 2

    worst = 0.0
    for _ in range(k):
        u = rng.standard_normal(len(y))
        u /= np.linalg.norm(u)
        exact = (4.0 * sd(u, 0.5 * t) - sd(u, t)) / 3.0
        uhu = float(u @ H @ u)
        worst = max(worst, abs(exact - uhu) / max(1.0, abs(uhu)))
    return worst


def convexify(H, rel=1e-8, abs_floor=1e-12):
    """B = H with eigenvalues below floor raised to floor; info on the spectrum."""
    w, V = np.linalg.eigh(H)
    floor = max(abs_floor, rel * float(np.max(np.abs(w)))) if len(w) else abs_floor
    wc = np.maximum(w, floor)
    B = (V * wc) @ V.T
    B = 0.5 * (B + B.T)
    return B, {"clipped": int(np.sum(w < floor)), "lam_min": float(w[0]) if len(w) else 0.0,
               "lam_max": float(w[-1]) if len(w) else 0.0, "floor": floor}


def rows_in_reach(s, norm1, delta):
    """Indices of rows that some d with |d|_inf <= delta could make negative (the rest provably stay > 0)."""
    return np.flatnonzero(np.asarray(s, float) <= np.asarray(norm1, float) * delta * (1.0 + 1e-9) + 1e-12)


def qp_settings(clarabel, time_limit):
    st = clarabel.DefaultSettings()
    applied = {}
    for k, v in QP_SETTINGS + (("time_limit", float(time_limit)),):
        try:
            setattr(st, k, v)
            applied[k] = v
        except Exception as exc:  # reported, never hidden
            applied[k] = "not set: %r" % (exc,)
    return st, applied


def qp_step(clarabel, g, B, G_F, s_F, Es, r_eq, delta, time_limit=600.0):
    """Clarabel solution d of min g.d + d'Bd/2 s.t. Es d = r_eq, G_F d >= -s_F, |d|_inf <= delta.
    Returns (d or None, info)."""
    n = len(g)
    scale = 1.0 / max(float(np.sum(np.abs(g))) * delta, 1e-300)   # objective O(1) on the box
    P = sparse.triu(sparse.csc_matrix(np.asarray(B, float) * scale)).tocsc()
    q = np.ascontiguousarray(np.asarray(g, float) * scale)
    I = sparse.identity(n, format="csr")
    blocks, rhs = [sparse.csr_matrix(Es)], [np.asarray(r_eq, float)]
    nF = int(G_F.shape[0])
    if nF:
        blocks.append(-sparse.csr_matrix(G_F))
        rhs.append(np.asarray(s_F, float))
    blocks += [I, -I]
    rhs += [np.full(n, float(delta)), np.full(n, float(delta))]
    Amat = sparse.vstack(blocks).tocsc()
    P.sort_indices()
    Amat.sort_indices()
    b = np.ascontiguousarray(np.concatenate(rhs))
    neq = int(Es.shape[0])
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(int(Amat.shape[0]) - neq)]
    st, applied = qp_settings(clarabel, time_limit)
    info = {"rows": nF, "scale": scale, "settings": applied}
    try:
        sol = clarabel.DefaultSolver(P, q, Amat, b, cones, st).solve()
    except Exception as exc:  # reported, never hidden
        info["error"] = repr(exc)
        return None, info
    info.update({"status": str(sol.status), "solve_time": float(getattr(sol, "solve_time", float("nan"))),
                 "qp_iterations": int(getattr(sol, "iterations", -1))})
    d = np.asarray(sol.x, float).ravel()
    if d.shape != (n,) or not np.all(np.isfinite(d)):
        info["error"] = "no finite solution"
        return None, info
    return d, info


def sqp(fam, e, Y0, deadline, tr, delta0=DELTA0, delta_max=DELTA_MAX, ftol=FTOL, max_iters=100000, h=H_STEP,
        on_iter=None):
    """Trust-region SQP from Y0 (module docstring). tr keeps the best exactly admissible body; returns a record."""
    import clarabel
    N = len(e) - 1
    shp = (fam.C + 1, N)
    t0 = time.time()
    Gm, cvec, E, rhs = fam.constraints(e)
    n = int(Gm.shape[1])
    Gs = sparse.csr_matrix(Gm)
    Es = sparse.csr_matrix(E)
    norm1 = np.abs(Gm).sum(axis=1)
    y = np.asarray(Y0, float).ravel().copy()
    tr.offer(y)
    J, g = fg(fam, e, y, shp)
    delta = float(delta0)
    out = {"solver": "trust-region SQP; central-difference Hessian of the analytic gradient; Clarabel QP",
           "rows_total": int(Gm.shape[0]), "n_variables": n, "delta0": delta0, "delta_max": delta_max,
           "ftol": ftol, "h": h, "setup_seconds": time.time() - t0, "iterations": [], "stop": None}
    while True:
        if time.time() >= deadline or tr.hit_deadline:
            out["stop"] = "deadline"
            break
        if len(out["iterations"]) >= max_iters:
            out["stop"] = "max_iterations"
            break
        if delta < DELTA_MIN:
            out["stop"] = "stalled"
            break
        th = time.time()
        H, asym = hessian_fd(fam, e, y, h)
        B, cinfo = convexify(H)
        t_h = time.time() - th
        s = Gm @ y + cvec
        F = rows_in_reach(s, norm1, delta)
        r_eq = rhs - E @ y
        tq = time.time()
        d, qinfo = qp_step(clarabel, g, B, Gs[F], s[F], Es, r_eq, delta, max(1.0, deadline - time.time()))
        t_q = time.time() - tq
        if "qp_settings" not in out:
            out["qp_settings"] = qinfo.get("settings")
        qinfo.pop("settings", None)
        rec = {"it": len(out["iterations"]) + 1, "J": J, "delta": delta, "rows": int(len(F)), "asym": asym,
               "hess_seconds": t_h, "qp_seconds": t_q, "qp": qinfo, "clipped": cinfo["clipped"],
               "lam_min": cinfo["lam_min"], "lam_max": cinfo["lam_max"], "accepted": False}
        converged = False
        if d is None:
            rec["reject"] = "qp failed"
            delta *= 0.25
        else:
            step = float(np.max(np.abs(d))) if n else 0.0
            pred = -float(g @ d + 0.5 * (d @ (B @ d)))
            rec.update({"step": step, "pred": pred})
            if not math.isfinite(pred):
                rec["reject"] = "pred not finite"
                delta *= 0.25
            elif abs(pred) < ftol:
                converged = True
                out["stop"] = "converged" if (step < 0.8 * delta or delta >= 1e-3) else "stalled_small_radius"
            elif pred < 0:
                rec["reject"] = "pred < 0 (inexact QP)"
                delta = 0.25 * (min(delta, step) if step > 0 else delta)
            else:
                y_new = y + d
                lin = float(np.min(Gm @ y_new + cvec))
                J_new, g_new = fg(fam, e, y_new, shp)
                ared = J - J_new
                rho = ared / pred
                adm = fam.admissibility(y_new.reshape(shp), e) if lin >= LIN_TOL else -math.inf
                rec.update({"ared": ared, "rho": rho, "lin_min": lin, "slack": adm})
                if rho >= 0.1 and adm >= TOL and math.isfinite(J_new):
                    y, J, g = y_new, J_new, g_new
                    rec["accepted"] = True
                    tr.offer(y)
                if rec["accepted"] and rho > 0.75 and step >= 0.8 * delta:
                    delta = min(2.0 * delta, delta_max)
                elif (not rec["accepted"]) or rho < 0.25:
                    delta = 0.25 * (min(delta, step) if step > 0 else delta)
        rec["seconds"] = time.time() - tr.t0
        rec["J_best"] = float(tr.best_J)
        out["iterations"].append(rec)
        print("SQP it=%d seconds=%.0f J_best=%.12f pred=%s ared=%s rho=%s step=%s delta_next=%.2e rows=%d "
              "clipped=%d lam_min=%.2e hess_s=%.1f qp_s=%.1f qp=%s/%s accepted=%s%s"
              % (rec["it"], rec["seconds"], tr.best_J, "%.2e" % rec["pred"] if "pred" in rec else "-",
                 "%.2e" % rec["ared"] if "ared" in rec else "-", "%.3f" % rec["rho"] if "rho" in rec else "-",
                 "%.2e" % rec["step"] if "step" in rec else "-", delta, rec["rows"], rec["clipped"],
                 rec["lam_min"], t_h, t_q, qinfo.get("status"), qinfo.get("qp_iterations"), rec["accepted"],
                 (" reject=" + rec["reject"]) if "reject" in rec else ""), flush=True)
        if on_iter is not None:
            on_iter(out)
        try:
            tr(y)
        except StopIteration:
            pass
        if converged:
            break
    out["delta_final"] = delta
    out["n_iterations"] = len(out["iterations"])
    return out


def first_time_at_most(iterations, target):
    """Seconds (tracker clock) of the first SQP iteration whose best J is <= target, or None."""
    for r in iterations:
        if r["J_best"] <= target:
            return r["seconds"]
    return None


def outcome_of(J, all_pass):
    if not all_pass:
        return "gate failure"
    if J < RECORD_7G - 1e-7:
        return "record candidate"
    if J < LZ - 1e-7:
        return "below LZ"
    if J <= M32C_J - 1e-5:
        return "progress"
    return "stall"


def run(results_path, out_dir, ckpt_dir, budget_minutes, reserve_minutes=50.0, seed=22):
    t_start = time.time()
    end_time = t_start + budget_minutes * 60.0
    os.makedirs(out_dir, exist_ok=True)
    if not (ckpt_dir and ckpt_dir_usable(ckpt_dir)):
        ckpt_dir = out_dir
    ckpt = os.path.join(ckpt_dir, CKPT_NAME)
    rng = np.random.default_rng(seed)
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
                "clarabel": clarabel_version(), "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS")}
    R = {"arm": "22f", "M32C_J": M32C_J, "LZ": LZ, "record_7g": RECORD_7G, "control_22e_v1": {
        "it10": TRAJ_22E_IT10, "it80": TRAJ_22E_IT80}, "versions": versions, "budget_minutes": budget_minutes,
         "reserve_minutes": reserve_minutes, "checkpoint": ckpt, "gates": {}, "measure": {}, "pred": {}}
    G = R["gates"]
    fname = os.path.join(out_dir, "arm22f_results.json")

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

    print("VERSIONS " + " ".join("%s=%s" % kv for kv in versions.items()), flush=True)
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

    # G2, G4, G6: embedding into M = 64, the gradient and the Hessian there
    fam = Z.Family(64)
    Y64 = fam.embed_from(fam32, Y32)
    J64e = fam.J(Y64, e)
    s64e = fam.admissibility(Y64, e)
    gw = A.grad_check(fam, e, Y64, rng)
    th = time.time()
    H, asym = hessian_fd(fam, e, Y64.ravel())
    h_seconds = time.time() - th
    hw = hessian_check(fam, e, Y64.ravel(), H, rng)
    G["G2_embed"] = {"pass": bool(abs(J64e - J32) <= 1e-11 and s64e >= TOL), "J_embedded": J64e, "slack": s64e}
    G["G4_gradient_M64"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
    G["G6_hessian_M64"] = {"pass": bool(hw <= 1e-6 and asym <= 1e-6), "worst_rel_error": hw, "asymmetry": asym,
                           "seconds": h_seconds}
    print("CHECK G2 embed J64=%.15f J32=%.15f slack=%.2e" % (J64e, J32, s64e), flush=True)
    print("CHECK G4 gradient M64 worst_abs_error=%.3e" % gw, flush=True)
    print("CHECK G6 hessian M64 worst_rel_error=%.3e asymmetry=%.3e seconds=%.1f" % (hw, asym, h_seconds),
          flush=True)
    del H
    save()
    if not (G["G2_embed"]["pass"] and G["G4_gradient_M64"]["pass"] and G["G6_hessian_M64"]["pass"]):
        return fail("G2_embed, G4_gradient_M64 or G6_hessian_M64")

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
    Tracker22f.ckpt_path = ckpt
    tr = Tracker22f(fam, e, shp, end_time - reserve_minutes * 60.0)

    def on_iter(o):
        R["sqp"] = o
        save()

    res = sqp(fam, e, start, end_time - reserve_minutes * 60.0, tr, on_iter=on_iter)
    R["sqp"] = res
    R["trajectory"] = list(tr.trajectory)
    R["checkpoint_errors"] = tr.ckpt_errors
    Yb = (tr.best_y if tr.best_y is not None else np.asarray(start, float).ravel()).reshape(shp)
    try:  # the final body is always in the output folder as well
        write_checkpoint(os.path.join(out_dir, "body_M64_sqp.json"), fam, e, Yb, fam.J(Yb, e),
                         fam.admissibility(Yb, e), tr.n)
    except Exception as exc:  # reported, never hidden
        print("BODY write failed %r" % (exc,), flush=True)
    d = A.describe(fam, e, Yb, "M64")
    d["below_LZ_by"] = LZ - d["J"]
    d["below_7g_by"] = RECORD_7G - d["J"]
    d["below_M32c_by"] = M32C_J - d["J"]
    yR, sR = A.repair(fam, e, Yb, start)
    if yR is not None:
        d["repaired_J"] = fam.J(yR.reshape(shp), e)
        d["repaired_slack"] = fam.admissibility(yR.reshape(shp), e)
        d["repair_blend"] = sR
    d["quad_check"] = quad_check(fam, e, Yb)
    R["measure"]["M64"] = d
    save()
    print("STAGE M64 " + A.line(d) + " below_LZ=%.3e below_7g=%.3e below_M32c=%.3e quad=%.1e"
          % (d["below_LZ_by"], d["below_7g_by"], d["below_M32c_by"], d["quad_check"]), flush=True)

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
    its = res["iterations"]
    n_it = max(1, len(its))
    t10 = first_time_at_most(its, TRAJ_22E_IT10[1])
    t80 = first_time_at_most(its, TRAJ_22E_IT80[1])
    P = R["pred"]
    P["P1_gates"] = G["all_pass"]
    P["P2_reach_22e_it80_value_within_5077s"] = bool(start_label == "embedded" and t80 is not None
                                                     and t80 <= TRAJ_22E_IT80[0])
    P["P3_converged"] = bool(res["stop"] == "converged")
    P["P4_below_LZ"] = bool(Jb < LZ - 1e-7)
    P["P5_at_most_2.1400"] = bool(Jb <= 2.1400)
    P["P6_below_7g"] = bool(Jb < RECORD_7G - 1e-7)
    outcome = outcome_of(Jb, G["all_pass"])
    R["summary"] = {"best_J": Jb, "start": start_label, "below_LZ_by": LZ - Jb, "below_7g_by": RECORD_7G - Jb,
                    "below_M32c_by": M32C_J - Jb, "sqp_iterations": len(its), "stop": res["stop"],
                    "seconds_to_22e_it10_value": t10, "seconds_to_22e_it80_value": t80,
                    "mean_seconds_per_iteration": (its[-1]["seconds"] / n_it) if its else None,
                    "mean_hess_seconds": sum(r["hess_seconds"] for r in its) / n_it,
                    "mean_qp_seconds": sum(r["qp_seconds"] for r in its) / n_it,
                    "accepted_steps": sum(1 for r in its if r["accepted"]),
                    "kkt_residual": R["kkt_residual"], "outcome_this_job": outcome}
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % G["all_pass"])
    print("MEASURE M64 J=%.12f below_LZ=%.3e below_7g=%.3e below_M32c=%.3e l=%.6f disk_gone_at=%s"
          % (Jb, LZ - Jb, RECORD_7G - Jb, M32C_J - Jb, d["l"], d["disk_gone_at"]))
    for k, v in P.items():
        print("PRED %s %s" % (k, "HELD" if v else "FAILED"))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="arm22_m32c_results.json")
    ap.add_argument("--out", default="results-arm22f")
    ap.add_argument("--ckpt-dir", default="")
    ap.add_argument("--budget-minutes", type=float, default=660.0)
    ap.add_argument("--reserve-minutes", type=float, default=50.0)
    args = ap.parse_args(argv)
    R = run(args.results, args.out, args.ckpt_dir, args.budget_minutes, args.reserve_minutes)
    return 0 if R["gates"].get("all_pass") else 1


if __name__ == "__main__":
    sys.exit(main())
