# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 7d (AMENDMENT-12.md): arm 7c's unit-test gate Q0 run one module per process, with a time limit
and periodic faulthandler stacks, then arm 7c's own grade (job_push_resume.grade) applied to the
unchanged arm 7c state files.

Usage:
  python grade_run7d.py --code-dir <arm 7c worktree> --state-dir <results7c> --out-dir <results7d>
         [--module-minutes 120] [--dump-minutes 20]
Internal child mode:
  python grade_run7d.py --child <test module> --dump-seconds <s>

Standard library only in this file; the imported arm 7c code decides what else is needed.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import subprocess
import sys
import time

ARM7C_COMMIT = "710b81e24d05925d3955ba67a1802b6a70c10f94"
PREREG_MODULES = ["test_exact_hull", "test_push", "test_push_resume", "test_certify"]
RUN_NAMES = ["push-s0", "push-s1"]
HERE = os.path.dirname(os.path.abspath(__file__))


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def code_first_path(code_dir):
    """sys.path with code_dir first and this script's folder (and the implicit '') removed."""
    code_dir = os.path.abspath(code_dir)
    rest = [p for p in sys.path if p and os.path.abspath(p) not in (HERE, code_dir)]
    return [code_dir] + rest


# ---------------------------------------------------------------- child: one test module

def child(module, dump_seconds):
    import faulthandler
    import unittest
    sys.path[:] = code_first_path(os.getcwd())
    if dump_seconds > 0:
        faulthandler.dump_traceback_later(dump_seconds, repeat=True, file=sys.stderr)
    suite = unittest.defaultTestLoader.loadTestsFromName(module)
    paths = {}
    for name in (module, "certify", "exact_hull", "job_push", "job_push_resume"):
        mod = sys.modules.get(name)
        if mod is not None and getattr(mod, "__file__", None):
            paths[name] = os.path.abspath(mod.__file__)
    print("PATHS " + json.dumps(paths, sort_keys=True), flush=True)
    res = unittest.TextTestRunner(stream=sys.stdout, verbosity=2).run(suite)
    if dump_seconds > 0:
        faulthandler.cancel_dump_traceback_later()
    paths = {}
    for name in (module, "certify", "exact_hull", "job_push", "job_push_resume"):
        mod = sys.modules.get(name)
        if mod is not None and getattr(mod, "__file__", None):
            paths[name] = os.path.abspath(mod.__file__)
    summary = {"module": module, "ran": res.testsRun, "failures": len(res.failures),
               "errors": len(res.errors), "skipped": len(res.skipped),
               "ok": bool(res.wasSuccessful()), "paths": paths}
    print("MODULE " + json.dumps(summary, sort_keys=True), flush=True)
    return 0 if summary["ok"] else 1


# ---------------------------------------------------------------- parent helpers

def parse_module_line(text):
    """The last 'MODULE {json}' line of a child's stdout, or None."""
    for line in reversed(text.splitlines()):
        if line.startswith("MODULE "):
            try:
                return json.loads(line[len("MODULE "):])
            except ValueError:
                return None
    return None


def tail(text, n):
    lines = text.splitlines()
    return lines[-n:]


def read_text(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def module_passed(m):
    return (m["exit"] == 0 and not m["timed_out"] and m["summary"] is not None
            and m["summary"]["ok"] and m["summary"]["ran"] > 0
            and m["summary"]["failures"] == 0 and m["summary"]["errors"] == 0
            and m["summary"]["skipped"] == 0)


def run_module(module, code_dir, out_dir, module_minutes, dump_minutes):
    so = os.path.join(out_dir, f"unittest_{module}.txt")
    se = os.path.join(out_dir, f"stderr_{module}.txt")
    dump_seconds = max(1, int(round(dump_minutes * 60))) if dump_minutes > 0 else 0
    cmd = [sys.executable, "-X", "faulthandler", os.path.abspath(__file__),
           "--child", module, "--dump-seconds", str(dump_seconds)]
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    t0 = time.monotonic()
    timed_out = False
    rc = None
    with open(so, "w", encoding="utf-8") as fo, open(se, "w", encoding="utf-8") as fe:
        try:
            p = subprocess.run(cmd, cwd=code_dir, stdout=fo, stderr=fe, env=env,
                               timeout=module_minutes * 60.0)
            rc = p.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
    out_text = read_text(so)
    err_text = read_text(se)
    m = {"module": module, "exit": rc, "timed_out": timed_out,
         "seconds": round(time.monotonic() - t0, 1),
         "summary": parse_module_line(out_text),
         "stdout_tail": tail(out_text, 6), "stderr_tail": tail(err_text, 40)}
    m["passed"] = module_passed(m)
    return m


def q0_from_modules(mods, modules, expected_modules):
    """run_tests-shaped dict (ran, failures, errors, skipped, ok_no_skips) plus detail."""
    s = [m["summary"] or {} for m in mods]
    same_list = list(modules) == list(expected_modules)
    ok = bool(mods) and same_list and len(mods) == len(modules) and all(m["passed"] for m in mods)
    return {"mode": "arm 7d: one process per module (AMENDMENT-12.md)",
            "ran": sum(x.get("ran", 0) for x in s),
            "failures": sum(x.get("failures", 0) for x in s),
            "errors": sum(x.get("errors", 0) for x in s) + sum(1 for m in mods if m["summary"] is None),
            "skipped": sum(x.get("skipped", 0) for x in s),
            "timed_out": [m["module"] for m in mods if m["timed_out"]],
            "module_list_matches_test_modules": same_list,
            "ok_no_skips": ok,
            "modules": mods}


def git_state(code_dir):
    try:
        head = subprocess.run(["git", "-C", code_dir, "rev-parse", "HEAD"], capture_output=True,
                              text=True, timeout=60)
        dirty = subprocess.run(["git", "-C", code_dir, "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError) as e:
        return {"head": None, "clean": False, "error": repr(e)}
    if head.returncode != 0:
        return {"head": None, "clean": False, "error": head.stderr.strip()[-300:]}
    return {"head": head.stdout.strip(), "clean": dirty.returncode == 0 and dirty.stdout.strip() == ""}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_states(state_dir):
    recs, hashes, problems = [], {}, []
    for name in RUN_NAMES:
        path = os.path.join(state_dir, "runs", name + ".json")
        try:
            with open(path, encoding="utf-8") as fh:
                rec = json.load(fh)
        except (OSError, ValueError) as e:
            problems.append(f"{path}: {e!r}")
            continue
        if rec.get("name") != name:
            problems.append(f"{path}: name is {rec.get('name')!r}, expected {name!r}")
            continue
        recs.append(rec)
        hashes[name] = sha256(path)
    return recs, hashes, problems


def import_grader(code_dir):
    """job_push_resume from code_dir (and job_push with it); refuse if they come from elsewhere."""
    import importlib
    code_dir = os.path.abspath(code_dir)
    old_path = list(sys.path)
    sys.path[:] = code_first_path(code_dir)
    try:
        for name in ("job_push_resume", "job_push"):
            sys.modules.pop(name, None)
        jpr = importlib.import_module("job_push_resume")
        jp = sys.modules.get("job_push")
    finally:
        sys.path[:] = old_path
    paths = {"job_push_resume": os.path.abspath(jpr.__file__),
             "job_push": os.path.abspath(jp.__file__) if jp is not None else None}
    ok = all(p is not None and os.path.dirname(p) == code_dir for p in paths.values())
    return jpr, paths, ok


def dump_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(tmp, path)


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--child")
    ap.add_argument("--dump-seconds", type=int, default=0)
    ap.add_argument("--code-dir")
    ap.add_argument("--state-dir")
    ap.add_argument("--out-dir")
    ap.add_argument("--module-minutes", type=float, default=120.0)
    ap.add_argument("--dump-minutes", type=float, default=20.0)
    ap.add_argument("--expected-commit", default=ARM7C_COMMIT,
                    help="'' skips the commit check (used only by test_grade_run7d.py)")
    ap.add_argument("--modules", default=",".join(PREREG_MODULES),
                    help="comma-separated; the pre-registered run uses the default")
    args = ap.parse_args(argv)
    if args.child:
        return child(args.child, args.dump_seconds)
    if not (args.code_dir and args.state_dir and args.out_dir):
        ap.error("--code-dir, --state-dir and --out-dir are required")
    code_dir = os.path.abspath(args.code_dir)
    os.makedirs(args.out_dir, exist_ok=True)
    out = {"study": "newton-tall-bodies arm 7d, pre-registered in AMENDMENT-12.md",
           "started": now(), "code_dir": code_dir, "python": sys.version.split()[0],
           "module_minutes": args.module_minutes, "dump_minutes": args.dump_minutes}
    path = os.path.join(args.out_dir, "grade7d.json")

    gs = git_state(code_dir)
    out["code_git"] = gs
    if args.expected_commit and not (gs.get("head") == args.expected_commit and gs.get("clean")):
        out["stopped"] = "code-dir is not the expected clean commit"
        dump_json(path, out)
        print("STOP code-dir", json.dumps(gs), "expected", args.expected_commit, flush=True)
        return 4

    recs, hashes, problems = load_states(args.state_dir)
    out["state_sha256"] = hashes
    if problems:
        out["stopped"] = "state files"
        out["state_problems"] = problems
        dump_json(path, out)
        print("STOP state", json.dumps(problems), flush=True)
        return 5

    modules = [m for m in args.modules.split(",") if m]
    mods = []
    for module in modules:
        m = run_module(module, code_dir, args.out_dir, args.module_minutes, args.dump_minutes)
        mods.append(m)
        s = m["summary"] or {}
        print("MODULE", module, "passed" if m["passed"] else "FAILED", "exit", m["exit"],
              "timed_out", m["timed_out"], "seconds", m["seconds"], "ran", s.get("ran"),
              "failures", s.get("failures"), "errors", s.get("errors"), "skipped", s.get("skipped"),
              flush=True)
        if m["timed_out"]:
            print("LAST-STARTED", module, (m["stdout_tail"] or ["<no output>"])[-1], flush=True)
        dump_json(path, dict(out, modules_so_far=mods))

    try:
        jpr, grader_paths, from_code_dir = import_grader(code_dir)
    except Exception as e:  # noqa: BLE001 - reported, then stop
        out["stopped"] = f"import job_push_resume failed: {e!r}"
        dump_json(path, dict(out, modules_so_far=mods))
        print("STOP import", repr(e), flush=True)
        return 6
    out["grader_paths"] = grader_paths
    if not from_code_dir:
        out["stopped"] = "job_push_resume/job_push not imported from code-dir"
        dump_json(path, dict(out, modules_so_far=mods))
        print("STOP grader-path", json.dumps(grader_paths), flush=True)
        return 6

    expected = list(getattr(jpr, "TEST_MODULES", []))
    tests = q0_from_modules(mods, modules, expected)
    out["tests"] = tests
    print("Q0D", json.dumps({k: v for k, v in tests.items() if k != "modules"}), flush=True)

    old_path = list(sys.path)
    sys.path[:] = code_first_path(code_dir)   # in case grade imports anything lazily
    try:
        g = jpr.grade(tests, recs)
    finally:
        sys.path[:] = old_path
    out["grading"] = g
    out["ended"] = now()
    certified = g.get("certified", {})
    runs = g.get("runs", {})
    rec_runs = list(g.get("certified_record_runs") or [])
    claimed = g.get("Q2_certified_record") == "pass" and bool(rec_runs)
    best_run, best_hi = None, None
    if claimed:
        from fractions import Fraction
        best_run = min(rec_runs, key=lambda n: Fraction(certified[n]["hi"]))
        best_hi = certified[best_run]["hi"]
    out["verdict"] = {"record_claimed": claimed, "run": best_run, "hi": best_hi}
    dump_json(path, out)
    for name, v in runs.items():
        c = certified.get(name, {})
        print("RUN", name, v.get("exact_value_str") or v.get("reason"), v.get("verify_poly_minus_exact"),
              v.get("verdict"), "CERT", c.get("hi"), c.get("verdict"), flush=True)
    print("SUMMARY " + json.dumps({k: v for k, v in g.items() if k not in ("runs", "certified")},
                                  default=str), flush=True)
    print(f"VERDICT record_claimed={'true' if claimed else 'false'} run={best_run or 'none'} "
          f"hi={best_hi or 'none'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
