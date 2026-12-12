# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Arm 7f of newton-tall-bodies (pre-registered in PREREG-ARM7F.md): continue the record push from the
certified arm 7e record body (push-s0, J_inf <= 2.1397762) with two new random streams.

The optimiser, the refinement, the three evaluators, the certificate and the record gates are the
UNCHANGED code of commit 710b81e (job_lz.py, job_push.py, job_push_resume.py, certify.py,
exact_hull.py, newton_hull.py, verify_poly.py), the commit whose full test suite passed in arm 7e
(49 tests, GRADE-ARM7E.md). Only these values are set from outside, before anything runs:

  job_push.BEST_SO_FAR      the record's exact-rim value (2.1397761001653413), so Q1 needs a gain >= 1e-6
  job_push_resume.RECORD_HI the record's certified upper end, so Q2 needs a certified gain >= 1e-6
  job_push.LEVELS7, POLISH  the refinement plan of each run (LEVELS below)
  job_push.PRED_LO/PRED_HI  this arm's exploratory point prediction

The start body is read from results7c/runs/push-s0.json at the commit that published it (bba0cd0) and
is checked against the certified record before use.

Usage: python arm7f.py --out OUT [--budget-minutes 270]
stdout lines: FETCH / CHECK / GATE / RUN / MEASURE / PRED / OUTCOME / SUMMARY.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import multiprocessing as mp
import os
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
from fractions import Fraction

REPO = "munimtechnologies/newton-tall-bodies"
CODE_COMMIT = "710b81e24d05925d3955ba67a1802b6a70c10f94"      # results7e/RUN-INFO.txt code_commit
STATE_COMMIT = "bba0cd0fad8be559dc7fc7c297cf2b1c46706a30"     # v0.9.23, published results7c/runs/push-s0.json
STATE_PATH = "results7c/runs/push-s0.json"
RECORD_VALUE = 2.1397761001653413                               # push-s0 best_value (exact-rim value)
RECORD_LO = "2.139776100165341130259666306825138992455115368"   # results7e/certified_7e.json
RECORD_HI = "2.139776100165341130259666306825138992455879904"
PRED_LO, PRED_HI = 2.1397745, 2.1397761                         # exploratory point prediction (PREREG P7f-5)
REPRO_TOL = 1e-12
SRC_NAME = "record-7e"
CODE_FILES = ["job_lz.py", "job_push.py", "job_push_resume.py", "certify.py", "exact_hull.py",
              "newton_hull.py", "verify_poly.py", "test_push.py", "test_push_resume.py", "test_certify.py",
              "test_exact_hull.py"]
FAST_TESTS = ["test_push", "test_push_resume", "test_certify"]
POLISH = (None, 0, 6000)
# (eps for new points, max new points, maxiter) per level; the polish level follows
LEVELS = {
    # finer offsets than arm 7c ever used (its last level was 1e-6)
    "push7f-a": [(1e-6, 500, 5000), (1e-6, 500, 5000), (3e-7, 500, 5000), (3e-7, 500, 5000),
                 (1e-7, 500, 5000)],
    # arm 7c's plan unchanged (job_push.LEVELS7 at 710b81e), restarted from the record with a new seed
    "push7f-b": [(3e-5, 300, 3000), (1e-5, 300, 3000), (1e-5, 400, 4000), (3e-6, 400, 4000),
                 (3e-6, 500, 5000), (1e-6, 500, 5000)],
}
SEEDS = {"push7f-a": 70, "push7f-b": 71}


def say(*parts):
    print(*parts, flush=True)


def get(url, timeout=300):
    req = urllib.request.Request(url, headers={"User-Agent": "newton-tall-bodies-arm7f"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def get_retry(url, tries=6, wait_s=60):
    last = None
    for i in range(tries):
        try:
            return get(url)
        except Exception as exc:  # reported, never hidden
            last = exc
            say("FETCH failed url=%s error=%r attempt=%d" % (url, exc, i + 1))
            if i + 1 < tries:
                time.sleep(wait_s)
    raise SystemExit("FETCH gave up: %r" % (last,))


# ---------------------------------------------------------------------------------------------
# pure helpers (tested in test_arm7f.py)
# ---------------------------------------------------------------------------------------------
def specs(budget_minutes):
    return [(name, SRC_NAME, SEEDS[name], float(budget_minutes)) for name in sorted(LEVELS)]


def check_state(state):
    """Problems with the published push-s0 state ([] = it is the certified record body)."""
    problems = []
    if not isinstance(state, dict):
        return ["state is not an object"]
    if state.get("best_value") != RECORD_VALUE:
        problems.append("best_value %r != %r" % (state.get("best_value"), RECORD_VALUE))
    cert = state.get("certify") or {}
    if cert.get("hi") != RECORD_HI or cert.get("lo") != RECORD_LO:
        problems.append("certify interval differs from the arm 7e record")
    params = state.get("best_params")
    if not isinstance(params, list) or not params or any(not isinstance(p, list) or len(p) != 3 for p in params):
        problems.append("best_params is not a non-empty list of 3-vectors")
    return problems


def make_src(results3, state):
    """Write the start file job_push_resume._resume_or_start reads; returns its path."""
    folder = os.path.join(results3, "newton-lz-v1", "runs")
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, SRC_NAME + ".json")
    with open(path, "w") as fh:
        json.dump({"best_params": state["best_params"], "best_value": state["best_value"],
                   "note": "arm 7e record body push-s0 (results7c/runs/push-s0.json at %s)" % STATE_COMMIT}, fh)
    return path


def configure(repo, levels=None):
    """Import the 710b81e modules from repo and set the arm 7f values (see the module docstring)."""
    if repo not in sys.path:
        sys.path.insert(0, repo)
    import job_push as jp
    import job_push_resume as jrs
    jp.BEST_SO_FAR = RECORD_VALUE
    jp.PRED_LO, jp.PRED_HI = PRED_LO, PRED_HI
    if levels is not None:
        jp.LEVELS7 = [tuple(level) for level in levels]
        jp.POLISH = POLISH
    jrs.RECORD_HI = RECORD_HI
    return jp, jrs


def gain(value):
    return RECORD_VALUE - float(value)


def outcome(q2_pass, best_value):
    if q2_pass:
        return "record"
    if best_value is not None and float(best_value) < RECORD_VALUE:
        return "progress"
    return "null"


# ---------------------------------------------------------------------------------------------
# the run
# ---------------------------------------------------------------------------------------------
def worker(spec, levels, repo, results3, out_dir):
    """Pool entry point (spawned process): set the arm 7f values, then run one unchanged 7c push."""
    _, jrs = configure(repo, levels)
    try:
        return jrs.run_resumable(tuple(spec), results3, out_dir, 1.0)
    except Exception as exc:  # StateError or anything else: reported, never hidden
        return {"name": spec[0], "status": "error", "error": "%s: %s" % (type(exc).__name__, exc)}


def fetch_code(tmp, out_dir):
    data = get_retry("https://codeload.github.com/%s/tar.gz/%s" % (REPO, CODE_COMMIT))
    say("FETCH code tarball commit=%s bytes=%d sha256=%s" % (CODE_COMMIT, len(data), hashlib.sha256(data).hexdigest()))
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
        tops = set(n.split("/")[0] for n in tf.getnames() if n != "pax_global_header")
        if len(tops) != 1:
            raise SystemExit("FETCH unexpected tarball layout %s" % sorted(tops)[:5])
        if hasattr(tarfile, "data_filter"):
            tf.extractall(tmp, filter="data")
        else:
            tf.extractall(tmp)
    repo = os.path.join(tmp, tops.pop())
    missing = [f for f in CODE_FILES if not os.path.exists(os.path.join(repo, f))]
    with open(os.path.join(out_dir, "code_sha256.txt"), "w") as fh:
        fh.write("commit %s\n" % CODE_COMMIT)
        for f in sorted(os.listdir(repo)):
            if f.endswith(".py"):
                with open(os.path.join(repo, f), "rb") as g:
                    fh.write("%s %s\n" % (hashlib.sha256(g.read()).hexdigest(), f))
    return repo, missing


def run_fast_tests(repo, out_dir):
    res = {}
    for mod in FAST_TESTS:
        t0 = time.time()
        path = os.path.join(out_dir, "unittest_%s.txt" % mod)
        with open(path, "w") as fo:
            rc = subprocess.call([sys.executable, "-m", "unittest", "-v", mod], cwd=repo, stdout=fo,
                                 stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONUNBUFFERED="1"))
        with open(path) as fh:
            text = fh.read()
        ran = [l for l in text.splitlines() if l.startswith("Ran ")]
        skipped = "skipped" in text.splitlines()[-1] if text.strip() else False
        res[mod] = {"exit": rc, "seconds": round(time.time() - t0, 1), "ran": ran[-1] if ran else None,
                    "skipped": bool(skipped)}
        say("GATE G1 module=%s exit=%d %s seconds=%.1f" % (mod, rc, res[mod]["ran"], time.time() - t0))
    ok = all(r["exit"] == 0 and not r["skipped"] for r in res.values())
    return {"modules": res, "ok_no_skips": ok,
            "note": "test_exact_hull not re-run: it passed 11/11 at this same commit in arm 7e (GRADE-ARM7E.md)"}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--budget-minutes", type=float, default=270.0)
    args = ap.parse_args(argv)
    out_dir = os.path.abspath(args.out)
    os.makedirs(out_dir, exist_ok=True)
    result_path = os.path.join(out_dir, "arm7f_results.json")
    res = {"study": "newton-tall-bodies arm 7f, pre-registered in PREREG-ARM7F.md",
           "code_commit": CODE_COMMIT, "state_commit": STATE_COMMIT, "record_value": RECORD_VALUE,
           "record_hi": RECORD_HI, "levels": {k: [list(l) for l in v] + [list(POLISH)] for k, v in LEVELS.items()},
           "specs": specs(args.budget_minutes), "python": sys.version.split()[0], "started": time.strftime(
               "%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    def save():
        with open(result_path, "w") as fh:
            json.dump(res, fh, indent=1, default=str)

    with tempfile.TemporaryDirectory(prefix="ntb7f-") as tmp:
        # G0: code and start body
        repo, missing = fetch_code(tmp, out_dir)
        state_raw = get_retry("https://raw.githubusercontent.com/%s/%s/%s" % (REPO, STATE_COMMIT, STATE_PATH))
        say("FETCH state %s@%s bytes=%d sha256=%s" % (STATE_PATH, STATE_COMMIT, len(state_raw),
                                                   hashlib.sha256(state_raw).hexdigest()))
        state = json.loads(state_raw.decode("utf-8"))
        problems = check_state(state) + ["missing code file %s" % f for f in missing]
        res["G0"] = {"pass": not problems, "problems": problems, "n_params": len(state.get("best_params") or [])}
        say("CHECK G0 pass=%s n_params=%d problems=%s" % (not problems, res["G0"]["n_params"], problems))
        save()
        if problems:
            res["outcome"] = "gate-failed"
            save()
            say("OUTCOME gate-failed G0")
            return 1
        results3 = os.path.join(out_dir, "r3")
        make_src(results3, state)

        # G1: the fast test modules at the same commit
        res["G1_tests"] = run_fast_tests(repo, out_dir)
        save()
        say("GATE G1 pass=%s" % res["G1_tests"]["ok_no_skips"])

        # the two pushes, in parallel
        try:
            import numpy, scipy, torch, mpmath  # noqa: F401  (versions for the record)
            res["versions"] = {"numpy": numpy.__version__, "scipy": scipy.__version__,
                               "torch": torch.__version__, "mpmath": mpmath.__version__}
        except Exception as exc:
            res["versions"] = {"error": repr(exc)}
        say("RUN versions %s" % json.dumps(res["versions"]))
        sys.path.insert(0, repo)
        ctx = mp.get_context("spawn")
        t0 = time.time()
        with ctx.Pool(len(LEVELS)) as pool:
            recs = pool.starmap(worker, [(list(s), LEVELS[s[0]], repo, results3, out_dir)
                                         for s in specs(args.budget_minutes)])
        res["wall_s"] = round(time.time() - t0, 1)

        # grading: the unchanged 7c functions with the arm 7f values
        jp, jrs = configure(repo)
        g = jrs.grade(res["G1_tests"], recs)
        res["grading"] = g
        runs = {}
        for r in recs:
            name = r.get("name")
            sv = r.get("start_value")
            hist = r.get("history") or []
            runs[name] = {"status": r.get("status"), "error": r.get("error"), "start_value": sv,
                          "repro_diff": None if sv is None else abs(float(sv) - RECORD_VALUE),
                          "best_value": r.get("best_value"),
                          "gain": None if r.get("best_value") is None else gain(r["best_value"]),
                          "n_params": len(r.get("best_params") or []), "used_s": r.get("used_s"),
                          "levels_done": len(hist),
                          "history": [(h["level"], h["eps"], h["value"], h["n_params"], h["used_s"]) for h in hist],
                          "eval_s": [s.get("eval_s") for s in r.get("sessions", [])],
                          "certify": {k: (r.get("certify") or {}).get(k) for k in ("lo", "hi", "width", "error")}}
            say("MEASURE %s status=%s start=%r best=%r gain=%r n_params=%d levels=%d used_s=%r" % (
                name, runs[name]["status"], sv, runs[name]["best_value"], runs[name]["gain"],
                runs[name]["n_params"], len(hist), r.get("used_s")))
            for h in runs[name]["history"]:
                say("MEASURE %s level=%d eps=%r value=%r n_params=%d used_s=%r" % ((name,) + tuple(h)))
            c = g["certified"].get(name, {})
            v = g["runs"].get(name, {})
            say("RUN %s exact=%s verify_minus_exact=%r verdict=%s CERT hi=%s verdict=%s" % (
                name, v.get("exact_value_str") or v.get("reason"), v.get("verify_poly_minus_exact"),
                v.get("verdict"), c.get("hi"), c.get("verdict")))
        res["runs"] = runs
        g2 = all(x["repro_diff"] is not None and x["repro_diff"] <= REPRO_TOL for x in runs.values())
        res["G2_reproduction"] = g2
        say("GATE G2 reproduction pass=%s diffs=%s" % (g2, [x["repro_diff"] for x in runs.values()]))
        bests = [x["best_value"] for x in runs.values() if x["best_value"] is not None]
        best = min(bests) if bests else None
        best_gain = None if best is None else gain(best)
        q2 = g.get("Q2_certified_record") == "pass"
        gates = res["G0"]["pass"] and res["G1_tests"]["ok_no_skips"] and g2
        preds = {
            "P7f-1 some run's optimiser value is below the record": None if best is None else best < RECORD_VALUE,
            "P7f-2 best gain is at most 1e-5": None if best_gain is None else best_gain <= 1e-5,
            "P7f-3 best gain is below 1e-6 (so Q2 fails)": None if best_gain is None else best_gain < 1e-6,
            "P7f-4 run a (finer offsets) ends lower than run b": (
                None if any(runs.get(n, {}).get("best_value") is None for n in LEVELS)
                else runs["push7f-a"]["best_value"] < runs["push7f-b"]["best_value"]),
            "P7f-5 best value in [2.1397745, 2.1397761]": None if best is None else PRED_LO <= best <= PRED_HI,
        }
        res["predictions"] = preds
        for k, v in preds.items():
            say("PRED %s -> %s" % (k, {True: "HELD", False: "FAILED", None: "NOT MEASURED"}[v]))
        res["outcome"] = outcome(q2 and gates, best) if gates else "gate-failed"
        res["best_value"], res["best_gain"] = best, best_gain
        res["ended"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        save()
        say("OUTCOME %s best=%r gain=%r Q1=%s Q2=%s certified_runs=%s" % (
            res["outcome"], best, best_gain, g.get("Q1_record"), g.get("Q2_certified_record"),
            g.get("certified_record_runs")))
        say("SUMMARY " + json.dumps({"outcome": res["outcome"], "best_value": best, "best_gain": best_gain,
                                     "Q0": g.get("Q0_tests"), "Q1": g.get("Q1_record"),
                                     "Q2": g.get("Q2_certified_record"), "G0": res["G0"]["pass"],
                                     "G1": res["G1_tests"]["ok_no_skips"], "G2": g2, "wall_s": res["wall_s"]}))
        return 0 if all(r.get("status") == "ok" for r in recs) else 3


if __name__ == "__main__":
    sys.exit(main())
