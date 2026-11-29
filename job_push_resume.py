# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 7c of newton-tall-bodies (pre-registered in AMENDMENT-8.md): the arm-7 record push, made
resumable so that a reboot costs at most one refinement level instead of the whole run.

Arm 7 (job_push.py, AMENDMENT-6.md) was started twice on Inspiron and both times the machine
rebooted before it could finish (NOTE-RUN7-REBOOT.md, GRADE-RUN8.md). This file runs the SAME plan
(job_push.SPECS, job_push.LEVELS7 and job_push.POLISH, the same optimiser job_lz.LZProblem, the same
budgets) but keeps its whole state on disk after every level:

  OUT/runs/<name>.json  current parameters, best parameters, the random generator's state, the
                        optimiser time used so far, the next level, every session, and the
                        evaluations once they exist.

Started again with the same --out-dir it continues where the last completed level left off: the
budget is optimiser time summed over sessions (time lost inside a killed level is not counted),
and the random stream continues from the saved state, so the refinement draws are those an
uninterrupted run would have made. A state file that exists but cannot be read is never
overwritten; that run is reported as an error instead.

After the optimisation, the best body of each run is evaluated by the three arm-7 evaluators
(newton_hull fine quadrature, verify_poly, exact_hull at 60 and 90 digits) and, new in arm 7c, by
the rigorous certifier of arm 8 (certify.py, AMENDMENT-7.md). The pre-registered record gate Q2
needs both arm 7's checks (job_push.judge_run) and a certified upper end at least 1e-6 below the
certified upper end of the current record body (GRADE-RUN8.md).

Usage: python job_push_resume.py --results3 R3 --out-dir OUT [--minutes-scale 1.0] [--skip-tests]
Exit code 0 when every run has finished and been graded, 3 otherwise.
"""
from __future__ import annotations

import argparse
import io
import json
import multiprocessing as mp
import os
import sys
import time
import traceback
import unittest
from fractions import Fraction

import job_push as jp

STATE_VERSION = 1
# certified upper end of J_inf for lz-free-s0 (results8/certify_results.json, GRADE-RUN8.md)
RECORD_HI = "2.139803452352976302338833548242770941146289757"
CERT_MARGIN = "0.000001"            # a certified record must lie at least this far below RECORD_HI
TEST_MODULES = ["test_exact_hull", "test_push", "test_push_resume", "test_certify"]


class StateError(RuntimeError):
    pass


def dump(path, obj):
    """Atomic, fsync'd JSON write (a reboot leaves either the old or the new file)."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def load(path):
    """The JSON object in path, or None if it cannot be read."""
    try:
        with open(path) as fh:
            obj = json.load(fh)
    except (OSError, ValueError):
        return None
    return obj if isinstance(obj, dict) else None


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


# ---------------------------------------------------------------------------------------------
# production problem and evaluators (imported lazily: torch is not needed by the tests)
# ---------------------------------------------------------------------------------------------
def real_problem():
    import torch
    import job_lz as jl
    torch.set_num_threads(1)
    return jl.LZProblem(k=2, delta=0.0, H=1.0)


def real_verify(prob, params):
    import job_lz as jl
    return jl.verify(prob, params, 0.0)


def real_exact(best_params):
    return jp.exact_check(best_params, 2)


def real_certify(best_params):
    import certify as ce
    import exact_hull as eh
    t0 = time.time()
    r = ce.certify(eh.dihedral_images(best_params, 2))
    r.pop("lo_frac", None)
    r.pop("hi_frac", None)                # "lo"/"hi" are outward-rounded decimal strings
    r["seconds"] = round(time.time() - t0, 1)
    return r


REAL_EVALUATORS = {"verify": real_verify, "exact": real_exact, "certify": real_certify}


# ---------------------------------------------------------------------------------------------
# one resumable run
# ---------------------------------------------------------------------------------------------
def _resume_or_start(spec, results3, path, scale, prob, np):
    name, src, seed, minutes = spec
    if os.path.exists(path):
        rec = load(path)
        if rec is None or rec.get("state_version") != STATE_VERSION or rec.get("name") != name:
            raise StateError(f"{path} exists but cannot be resumed; refusing to overwrite it")
        rng = np.random.default_rng(seed)
        rng.bit_generator.state = rec["rng_state"]
        return rec, rng, True
    with open(os.path.join(results3, "newton-lz-v1", "runs", src + ".json")) as fh:
        start = json.load(fh)
    params = np.asarray(start["best_params"], dtype=float)
    v0 = float(prob.value(params))
    rng = np.random.default_rng(seed)
    rec = {"state_version": STATE_VERSION, "name": name, "start_run": src, "seed": seed,
           "budget_minutes": minutes * scale, "start_stored_value": float(start["best_value"]),
           "start_value": v0, "next_level": 0, "used_s": 0.0, "params": params.tolist(),
           "rng_state": rng.bit_generator.state, "best_value": v0, "best_params": params.tolist(),
           "history": [], "sessions": [], "opt_done": False, "status": "running"}
    return rec, rng, False


def run_resumable(spec, results3, out_dir, scale, problem_factory=None, evaluators=None,
                  clock=time.time):
    """Run (or continue) one arm-7 push. Exceptions other than StateError are recorded in the
    state file; a BaseException (a kill, or the tests' simulated crash) leaves the last saved
    state in place, which is exactly what a reboot does."""
    import numpy as np
    name = spec[0]
    path = os.path.join(out_dir, "runs", f"{name}.json")
    plan = list(jp.LEVELS7) + [jp.POLISH]
    ev = evaluators or REAL_EVALUATORS
    prob = (problem_factory or real_problem)()
    rec, rng, resumed = _resume_or_start(spec, results3, path, scale, prob, np)
    session = {"started_at": _now(), "resumed": resumed, "at_level": rec["next_level"]}
    rec["sessions"].append(session)
    dump(path, rec)
    budget = float(rec["budget_minutes"]) * 60.0
    params = np.asarray(rec["params"], dtype=float)
    best = (float(rec["best_value"]), np.asarray(rec["best_params"], dtype=float))
    try:
        while not rec["opt_done"]:
            lvl = int(rec["next_level"])
            if lvl >= len(plan) or budget - float(rec["used_s"]) < 30:
                rec["opt_done"] = True
                dump(path, rec)
                break
            eps, max_new, maxiter = plan[lvl]
            t_lvl = clock()
            if eps is not None:
                try:
                    params = prob.refine(params, eps=eps, max_new=max_new, rng=rng)
                except Exception as exc:          # keep the current body; record why
                    rec.setdefault("refine_errors", []).append(f"level {lvl}: {type(exc).__name__}: {exc}")
            left = budget - float(rec["used_s"]) - (clock() - t_lvl)
            share = left / max(1, len(plan) - lvl)
            params, _ = prob.optimise(params, maxiter=maxiter, time_limit=share)
            params = prob.active(params)
            v = float(prob.value(params))
            if v < best[0]:
                best = (v, params.copy())
            rec["used_s"] = float(rec["used_s"]) + (clock() - t_lvl)
            rec["history"].append({"level": lvl, "eps": eps, "value": v, "minus_lz": v - jp.LZ,
                                   "minus_best_so_far": v - jp.BEST_SO_FAR, "n_params": int(len(params)),
                                   "n_off_axis": int(np.sum(params[:, 1] != 0.0)),
                                   "used_s": round(rec["used_s"], 1), "session": len(rec["sessions"]) - 1,
                                   "evals": int(getattr(prob, "n_eval", 0)),
                                   "failed_evals": int(getattr(prob, "n_fail", 0))})
            rec["params"] = params.tolist()
            rec["rng_state"] = rng.bit_generator.state
            rec["best_value"] = best[0]
            rec["best_params"] = best[1].tolist()
            rec["next_level"] = lvl + 1
            dump(path, rec)
        # evaluations: each runs once; one killed mid-way is run again in the next session, one
        # that raised is recorded and NOT retried (an error is a result, not a reason to re-roll)
        for key, field in (("verify", "verification"), ("exact", "exact"), ("certify", "certify")):
            if field in rec:
                continue
            t0 = clock()
            try:
                if key == "verify":
                    rec[field] = ev["verify"](prob, np.asarray(rec["best_params"], dtype=float))
                else:
                    rec[field] = ev[key](rec["best_params"])
            except Exception as exc:
                rec[field] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
            session.setdefault("eval_s", {})[key] = round(clock() - t0, 1)
            dump(path, rec)
        rec["status"] = "ok"
    except Exception as exc:
        rec["status"] = "error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec.setdefault("errors", []).append({"session": len(rec["sessions"]) - 1, "error": rec["error"]})
    session["ended_at"] = _now()
    dump(path, rec)
    return rec


def run_spec(spec, results3, out_dir, scale):
    """Pool entry point: never raises for a broken state file, reports it instead."""
    try:
        return run_resumable(spec, results3, out_dir, scale)
    except StateError as exc:
        return {"name": spec[0], "status": "error", "error": f"StateError: {exc}"}


# ---------------------------------------------------------------------------------------------
# grading (pure functions)
# ---------------------------------------------------------------------------------------------
def judge_certified(rec):
    """AMENDMENT-8.md, Q2's certificate condition for one run."""
    c = rec.get("certify") or {}
    if "hi" not in c or "lo" not in c:
        return {"verdict": "fail", "reason": "no certificate", "error": c.get("error")}
    record_hi = Fraction(RECORD_HI)
    hi = Fraction(c["hi"])
    checks = {"hi_below_record_by_margin": hi <= record_hi - Fraction(CERT_MARGIN),
              "max_height_le_1": bool(c.get("max_height_le_1"))}
    return {"verdict": "pass" if all(checks.values()) else "fail", "lo": c["lo"], "hi": c["hi"],
            "width": c.get("width"), "record_hi_minus_hi": float(record_hi - hi), "checks": checks}


def grade(tests, recs):
    """Q0 and Q1 exactly as arm 7 (job_push.grade); Q2 adds the certificate; P7 unchanged."""
    g = jp.grade(tests, recs)
    cert = {r.get("name", f"run{i}"): judge_certified(r) for i, r in enumerate(recs)}
    g["certified"] = cert
    both = sorted(n for n, c in cert.items()
                  if c["verdict"] == "pass" and g["runs"].get(n, {}).get("verdict") == "pass")
    g["Q2_certified_record"] = "pass" if (g["Q0_tests"] == "pass" and both) else "fail"
    g["certified_record_runs"] = both
    g["sessions"] = {r.get("name", f"run{i}"): len(r.get("sessions", [])) for i, r in enumerate(recs)}
    return g


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(TEST_MODULES)
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest_push_resume.txt"), "w") as fh:
        fh.write(buf.getvalue())
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok_no_skips": bool(res.wasSuccessful() and not res.skipped)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results3", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--minutes-scale", type=float, default=1.0)
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, "push_results.json")
    out = None
    if os.path.exists(path):
        out = load(path)
        if out is None:
            print(f"ERROR {path} exists but cannot be read; refusing to overwrite it", flush=True)
            return 9
        if out.get("minutes_scale") != args.minutes_scale:
            print("ERROR --minutes-scale differs from the first session", flush=True)
            return 8
    if out is None:
        out = {"study": "newton-tall-bodies arm 7c, pre-registered in AMENDMENT-8.md",
               "constants": {"best_so_far": jp.BEST_SO_FAR, "lz": jp.LZ, "record_margin": jp.RECORD_MARGIN,
                             "agree_tol": jp.AGREE_TOL, "precision_tol": jp.PREC_TOL,
                             "support_tol": jp.SUPPORT_TOL, "prediction": [jp.PRED_LO, jp.PRED_HI],
                             "record_hi": RECORD_HI, "cert_margin": CERT_MARGIN},
               "levels": list(jp.LEVELS7) + [list(jp.POLISH)], "specs": jp.SPECS,
               "minutes_scale": args.minutes_scale, "tests": None, "sessions": []}
    out["sessions"].append(_now())
    dump(path, out)
    print("SESSION", len(out["sessions"]), out["sessions"][-1], flush=True)
    ctx = mp.get_context("spawn")
    with ctx.Pool(len(jp.SPECS)) as pool:
        job = pool.starmap_async(run_spec, [(s, args.results3, args.out_dir, args.minutes_scale)
                                            for s in jp.SPECS])
        # the tests run in this process while the two pushes run (test_exact_hull can be slow);
        # they run once, and later sessions keep the first complete result
        if out.get("tests") is None and not args.skip_tests:
            out["tests"] = run_tests(args.out_dir)
            dump(path, out)
        print("Q0", out["tests"], flush=True)
        recs = job.get()
    out["runs"] = [{"name": r.get("name"), "status": r.get("status"), "error": r.get("error"),
                    "start_value": r.get("start_value"), "best_value": r.get("best_value"),
                    "n_params": len(r.get("best_params") or []), "sessions": len(r.get("sessions", [])),
                    "history": [(h["level"], h["value"]) for h in r.get("history", [])]} for r in recs]
    out["grading"] = grade(out["tests"], recs)
    dump(path, out)
    for name, v in out["grading"]["runs"].items():
        c = out["grading"]["certified"].get(name, {})
        print("RUN", name, v.get("exact_value_str") or v.get("reason"), v.get("verify_poly_minus_exact"),
              v["verdict"], "CERT", c.get("hi"), c.get("verdict"), flush=True)
    print("SUMMARY " + json.dumps({k: v for k, v in out["grading"].items() if k not in ("runs", "certified")}),
          flush=True)
    return 0 if all(r.get("status") == "ok" for r in recs) else 3


if __name__ == "__main__":
    sys.exit(main())
