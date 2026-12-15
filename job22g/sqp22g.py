#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 22g: the zonoid-schedule family at M = 128 (66 x 40 = 2,640 slopes), started straight from the converged
M = 32 body of arm 22c (embedded twice: 32 -> 64 -> 128), optimised by the unchanged trust-region SQP of arm 22f
(PREREG-ARM22G.md).

Why: the family's values fall with M (M = 4, 8, 16, 32: 2.143172, 2.141813, 2.140748, 2.140227). If the gains keep
halving, its limit is near 2.13973, below the certified record of arm 7g (2.13976360), and the best known body
would have a short description in words. Arm 22f (M = 64) and 22e-v2 wait for slots on the Blade. M = 128 is the
next point of the curve; this job runs it on whichever machine has room, without waiting for M = 64.

Everything numerical comes from sqp22f.py (commit a4d5553, fetched by fetch22g.py) and zonoid20.py / arm22a.py
(sha256-pinned by fetch22e.py): the finite-difference Hessian of the analytic gradient, the eigenvalue floor, the
exact trust-region row filter, the Clarabel QP and the acceptance and radius rules. New here: the double
embedding, the M = 128 gates, the predictions of PREREG-ARM22G.md, a checkpoint of its own, the peak memory, and
the order of the end of the run (the summary is printed before the KKT residual, which may be slow at this size).
One setting is added to the QP: Clarabel's max_threads = the job's CPU count (logged; if refused, logged too).
"""
import os

THREADS = "2"
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, THREADS)

import argparse
import json
import math
import sys
import time

import numpy as np
import scipy

import sqp22f as S
import arm22a as A
import zonoid20 as Z

M_FROM = 32
M_TO = 128
N_LEVELS = 40
CKPT_NAME = "checkpoint_M128_sqp.json"
REF_22E_IT80 = S.TRAJ_22E_IT80[1]     # 2.140065113552: arm 22e-v1's logged M = 64 best (uncertified)
P5_LEVEL = 2.1400
P6_LEVEL = 2.13990
S.QP_SETTINGS = tuple(S.QP_SETTINGS) + (("max_threads", int(THREADS)),)


class Tracker22g(S.Tracker22f):
    """The arm 22f tracker with its own label and checkpoint path."""
    every = 1
    ckpt_path = None
    label = "M%d" % M_TO


def doubling_chain(m_from, m_to):
    """[Family(m_from), Family(2 m_from), ..., Family(m_to)], or None if m_to is not m_from times a power of 2."""
    if m_from < 1 or m_to < m_from:
        return None
    chain = [Z.Family(m_from)]
    m = m_from
    while m < m_to:
        m *= 2
        chain.append(Z.Family(m))
    return chain if chain[-1].M == m_to else None


def embed_chain(chain, Y):
    """Slopes of the same body in every family of the chain (Y belongs to chain[0])."""
    Ys = [np.asarray(Y, float)]
    for a, b in zip(chain[:-1], chain[1:]):
        Ys.append(b.embed_from(a, Ys[-1]))
    return Ys


def predictions(J, stop, all_pass):
    return {"P1_gates": bool(all_pass),
            "P2_converged": bool(stop == "converged"),
            "P3_below_LZ": bool(J < S.LZ - 1e-7),
            "P4_at_most_22e_v1_M64_log": bool(J <= REF_22E_IT80),
            "P5_at_most_2.1400": bool(J <= P5_LEVEL),
            "P6_at_most_2.13990": bool(J <= P6_LEVEL),
            "P7_below_7g": bool(J < S.RECORD_7G - 1e-7)}


def peak_rss_mb():
    try:
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0   # KiB on Linux
    except Exception:  # not available on this platform
        return None


def run(results_path, out_dir, ckpt_dir, budget_minutes, reserve_minutes=50.0, seed=22, m_from=M_FROM, m_to=M_TO,
        expected_J=S.M32C_J, n_levels=N_LEVELS, body_key="M32_continue", enforce_pins=True, kkt_margin_minutes=5.0):
    t_start = time.time()
    end_time = t_start + budget_minutes * 60.0
    label = "M%d" % m_to
    os.makedirs(out_dir, exist_ok=True)
    if not (ckpt_dir and S.ckpt_dir_usable(ckpt_dir)):
        ckpt_dir = out_dir
    ckpt = os.path.join(ckpt_dir, CKPT_NAME if m_to == M_TO else "checkpoint_%s_sqp.json" % label)
    rng = np.random.default_rng(seed)
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
                "clarabel": S.clarabel_version(), "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS")}
    R = {"arm": "22g", "m_from": m_from, "m_to": m_to, "start_J_expected": expected_J, "LZ": S.LZ,
         "record_7g": S.RECORD_7G, "ref_22e_v1_M64_log": REF_22E_IT80, "versions": versions,
         "qp_settings_requested": [list(kv) for kv in S.QP_SETTINGS], "budget_minutes": budget_minutes,
         "reserve_minutes": reserve_minutes, "checkpoint": ckpt, "gates": {}, "measure": {}, "pred": {}}
    G = R["gates"]
    fname = os.path.join(out_dir, "arm22g_results.json")

    def save():
        R["seconds"] = time.time() - t_start
        R["peak_rss_mb"] = peak_rss_mb()
        with open(fname, "w") as f:
            json.dump(R, f, indent=1)

    def fail(name):
        G["all_pass"] = False
        save()
        print("GATE %s FAIL" % name)
        print("GATE all_pass False")
        return R

    print("VERSIONS " + " ".join("%s=%s" % kv for kv in versions.items()), flush=True)
    G["G0_pins"] = {"pass": S.check_pins(versions) if enforce_pins else True, "wanted": S.PINS,
                    "enforced": bool(enforce_pins)}
    if not G["G0_pins"]["pass"]:
        return fail("G0_pins")

    # G1: the start body is reproduced
    M, e, Yf, J_file = S.load_body(results_path, body_key)
    chain = doubling_chain(m_from, m_to)
    if chain is None:
        G["G2_embed"] = {"pass": False, "error": "m_to is not m_from times a power of 2"}
        return fail("G2_embed")
    fam_from = chain[0]
    shape_ok = bool(M == m_from and Yf.shape == (fam_from.C + 1, n_levels) and len(e) == n_levels + 1)
    Jf = fam_from.J(Yf, e) if shape_ok else math.nan
    sf = fam_from.admissibility(Yf, e) if shape_ok else -math.inf
    mesh_err = float(np.max(np.abs(e - Z.mesh(n_levels)))) if len(e) == n_levels + 1 else math.inf
    G["G1_reproduce"] = {"pass": bool(shape_ok and abs(Jf - expected_J) <= 1e-12 and abs(J_file - expected_J) <= 1e-15
                                      and sf >= S.TOL and mesh_err <= 1e-15),
                         "J": Jf, "J_file": J_file, "slack": sf, "mesh_err": mesh_err}
    print("CHECK G1 M=%d J=%.15f expected=%.15f slack=%.2e mesh_err=%.1e" % (m_from, Jf, expected_J, sf, mesh_err),
          flush=True)
    if not G["G1_reproduce"]["pass"]:
        return fail("G1_reproduce")

    # G2: every embedding keeps J and admissibility; G4, G6: gradient and Hessian at M = m_to
    Ys = embed_chain(chain, Yf)
    steps = []
    for fam_k, Y_k in zip(chain[1:], Ys[1:]):
        Jk = fam_k.J(Y_k, e)
        sk = fam_k.admissibility(Y_k, e)
        steps.append({"M": fam_k.M, "J": Jk, "slack": sk, "n_variables": int(Y_k.size)})
        print("CHECK G2 embed M=%d J=%.15f slack=%.2e n=%d" % (fam_k.M, Jk, sk, Y_k.size), flush=True)
    G["G2_embed"] = {"pass": bool(len(steps) >= 1 and all(abs(s["J"] - Jf) <= 1e-11 and s["slack"] >= S.TOL
                                                           for s in steps)), "steps": steps}
    fam = chain[-1]
    Y0 = Ys[-1]
    del Ys
    gw = A.grad_check(fam, e, Y0, rng)
    th = time.time()
    H, asym = S.hessian_fd(fam, e, Y0.ravel())
    h_seconds = time.time() - th
    hw = S.hessian_check(fam, e, Y0.ravel(), H, rng)
    del H
    G["G4_gradient"] = {"pass": bool(gw < 1e-6), "worst_abs_error": gw}
    G["G6_hessian"] = {"pass": bool(hw <= 1e-6 and asym <= 1e-6), "worst_rel_error": hw, "asymmetry": asym,
                       "seconds": h_seconds}
    print("CHECK G4 gradient %s worst_abs_error=%.3e" % (label, gw), flush=True)
    print("CHECK G6 hessian %s worst_rel_error=%.3e asymmetry=%.3e seconds=%.1f" % (label, hw, asym, h_seconds),
          flush=True)
    save()
    if not (G["G2_embed"]["pass"] and G["G4_gradient"]["pass"] and G["G6_hessian"]["pass"]):
        return fail("G2_embed, G4_gradient or G6_hessian")

    # G5 (only when a checkpoint exists): resume from it
    J0 = fam.J(Y0, e)
    start, start_label = Y0, "embedded"
    if os.path.exists(ckpt):
        Yc, info = S.load_checkpoint(ckpt, fam, e)
        G["G5_resume"] = {"pass": Yc is not None, "info": info}
        print("RESUME checkpoint=%s pass=%s J=%s iterations=%s error=%s"
              % (ckpt, Yc is not None, info.get("J"), info.get("iterations"), info.get("error")), flush=True)
        if Yc is not None and info["J"] < J0:
            start, start_label = Yc, "checkpoint"
    R["start"] = {"label": start_label, "J": fam.J(start, e), "slack": fam.admissibility(start, e)}
    save()

    shp = (fam.C + 1, len(e) - 1)
    Tracker22g.ckpt_path = ckpt
    Tracker22g.label = label
    tr = Tracker22g(fam, e, shp, end_time - reserve_minutes * 60.0)

    def on_iter(o):
        R["sqp"] = o
        save()

    res = S.sqp(fam, e, start, end_time - reserve_minutes * 60.0, tr, on_iter=on_iter)
    R["sqp"] = res
    R["trajectory"] = list(tr.trajectory)
    R["checkpoint_errors"] = tr.ckpt_errors
    Yb = (tr.best_y if tr.best_y is not None else np.asarray(start, float).ravel()).reshape(shp)
    try:  # the final body is always in the output folder as well
        S.write_checkpoint(os.path.join(out_dir, "body_%s_sqp.json" % label), fam, e, Yb, fam.J(Yb, e),
                           fam.admissibility(Yb, e), tr.n, label)
    except Exception as exc:  # reported, never hidden
        print("BODY write failed %r" % (exc,), flush=True)
    d = A.describe(fam, e, Yb, label)
    d["below_LZ_by"] = S.LZ - d["J"]
    d["below_7g_by"] = S.RECORD_7G - d["J"]
    d["below_start_by"] = expected_J - d["J"]
    d["below_22e_v1_M64_log_by"] = REF_22E_IT80 - d["J"]
    yR, sR = A.repair(fam, e, Yb, start)
    if yR is not None:
        d["repaired_J"] = fam.J(yR.reshape(shp), e)
        d["repaired_slack"] = fam.admissibility(yR.reshape(shp), e)
        d["repair_blend"] = sR
    d["quad_check"] = S.quad_check(fam, e, Yb)
    R["measure"][label] = d
    save()
    print("STAGE %s " % label + A.line(d) + " below_LZ=%.3e below_7g=%.3e below_start=%.3e quad=%.1e"
          % (d["below_LZ_by"], d["below_7g_by"], d["below_start_by"], d["quad_check"]), flush=True)

    G["G3_reported"] = {"pass": bool(d["slack"] >= S.TOL and d["split_error"] <= 1e-9 and d["quad_check"] <= 1e-10)}
    G["all_pass"] = bool(all(v["pass"] for v in G.values() if isinstance(v, dict)))

    Jb = d["J"]
    its = res["iterations"]
    n_it = max(1, len(its))
    R["pred"] = predictions(Jb, res["stop"], G["all_pass"])
    outcome = S.outcome_of(Jb, G["all_pass"])
    R["summary"] = {"best_J": Jb, "start": start_label, "below_LZ_by": S.LZ - Jb, "below_7g_by": S.RECORD_7G - Jb,
                    "below_start_by": expected_J - Jb, "below_22e_v1_M64_log_by": REF_22E_IT80 - Jb,
                    "n_variables": res.get("n_variables"), "rows_total": res.get("rows_total"),
                    "sqp_iterations": len(its), "stop": res["stop"],
                    "mean_seconds_per_iteration": (its[-1]["seconds"] / n_it) if its else None,
                    "mean_hess_seconds": sum(r["hess_seconds"] for r in its) / n_it,
                    "mean_qp_seconds": sum(r["qp_seconds"] for r in its) / n_it,
                    "accepted_steps": sum(1 for r in its if r["accepted"]),
                    "peak_rss_mb": peak_rss_mb(), "outcome_this_job": outcome}
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % G["all_pass"])
    print("MEASURE %s J=%.12f below_LZ=%.3e below_7g=%.3e below_start=%.3e l=%.6f disk_gone_at=%s"
          % (label, Jb, S.LZ - Jb, S.RECORD_7G - Jb, expected_J - Jb, d["l"], d["disk_gone_at"]))
    for k, v in R["pred"].items():
        print("PRED %s %s" % (k, "HELD" if v else "FAILED"))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start), flush=True)

    # KKT residual on the full constraint set, last (it is not a gate or a prediction)
    if time.time() < end_time - kkt_margin_minutes * 60.0:
        Gm, cvec, E, rhs = fam.constraints(e)
        g = fam.J_grad(Yb, e)[1].ravel()
        R["kkt_residual"] = Z.kkt_residual(g, Gm, cvec, E, Yb.ravel())
        del Gm
    else:
        R["kkt_residual"] = "skipped: time"
    R["summary"]["kkt_residual"] = R["kkt_residual"]
    save()
    print("KKT %s" % (R["kkt_residual"],), flush=True)
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="arm22_m32c_results.json")
    ap.add_argument("--out", default="results-arm22g")
    ap.add_argument("--ckpt-dir", default="")
    ap.add_argument("--budget-minutes", type=float, default=660.0)
    ap.add_argument("--reserve-minutes", type=float, default=50.0)
    args = ap.parse_args(argv)
    R = run(args.results, args.out, args.ckpt_dir, args.budget_minutes, args.reserve_minutes)
    return 0 if R["gates"].get("all_pass") else 1


if __name__ == "__main__":
    sys.exit(main())
