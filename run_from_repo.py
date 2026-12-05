#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Run one pre-registered plan of github.com/munimtechnologies/newton-tall-bodies at the current main commit.

Downloads the main tarball (public, no credentials), waits (up to 60 minutes) until every file the plan needs is
in it, extracts it, records the commit and the sha256 of every .py file, and runs the plan's steps in the tree.
Each step's output goes to a file in OUT_DIR; key lines are echoed to stdout. A failing step does not stop the
next one (the pre-registrations ask for the run whether or not the tests pass).

Usage: python run_from_repo.py PLAN OUT_DIR
"""
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request

REPO = "munimtechnologies/newton-tall-bodies"
UA = {"User-Agent": "newton-tall-bodies-runner"}
KEYS = ("Ran ", "OK", "FAILED", "FAIL:", "ERROR:", "AssertionError", "SUMMARY", "RUN ", "BODY ", "SPLIT",
        "HOELDER", "LAWS ", "PATH ", "Traceback", "F0c ", "CHECK ")

FINE_NEED = ["PREREG-COUPLED-FINE.md", "coupled_fine.py", "test_coupled_fine.py", "coupled_bound.py",
             "test_coupled_bound.py"]
FINER_NEED = FINE_NEED + ["PREREG-COUPLED-FINER.md", "coupled_finer.py", "test_coupled_finer.py"]
SPLIT_NEED = ["PREREG-COUPLED-SPLIT.md", "coupled_split.py", "test_coupled_split.py", "coupled_bound.py",
              "test_coupled_bound.py"]
S13_NEED = ["PREREG-ARM13S.md", "NOTE-ARM13S-SPLIT.md", "arm13s_split.py", "test_arm13s.py", "arm13b_dp.py",
            "arm13c_dp.py", "lemma_b.py"]
VERIFY_NEED = ["PREREG-FLOOR-VERIFY.md", "floor_verify.py", "test_floor_verify.py", "coupled_bound.py"]
VERIFY_SPLIT_NEED = VERIFY_NEED + ["PREREG-FLOOR-VERIFY-SPLIT.md", "floor_verify_split.py",
                                   "test_floor_verify_split.py", "coupled_split.py"]
FSPLIT_NEED = ["PREREG-FINITE-SPLIT.md", "finite_split.py", "test_finite_split.py", "finite_bound.py",
               "coupled_bound.py", "results12/finite_results.json"]
FVERIFY_NEED = FSPLIT_NEED + ["PREREG-FLOOR-VERIFY-FINITE.md", "floor_verify_finite.py",
                              "test_floor_verify_finite.py"]
P13_NEED = ["PREREG-ARM13P.md", "arm13p_path.py", "test_arm13p.py", "arm13a3_coupled.py", "arm13a2_diag.py",
            "arm13a_paths.py", "lemma_b.py", "results10c/plan-D/split_out/coupled_split_results.json"]
Q13_NEED = P13_NEED + ["GRADE-ARM13P.md", "PREREG-ARM13Q.md", "arm13q_sweep.py", "test_arm13q.py"]


def _finer(plan):
    return {"need": FINER_NEED,
            "steps": [("unittest_coupled_finer.txt", ["-m", "unittest", "-v", "test_coupled_finer"], True),
                      ("unittest_coupled_fine.txt", ["-m", "unittest", "-v", "test_coupled_fine"], True),
                      ("unittest_coupled_bound.txt", ["-m", "unittest", "-v", "test_coupled_bound"], True),
                      ("stdout.txt", ["coupled_finer.py", "{out}/finer_out", plan], False)]}


def _fsplit(plan):
    return {"need": FSPLIT_NEED,
            "steps": [("unittest_finite_split.txt", ["-m", "unittest", "-v", "test_finite_split"], True),
                      ("stdout.txt", ["finite_split.py", "{out}/fsplit_out", plan], False)]}


def _fverify(plan):
    return {"need": FVERIFY_NEED,
            "steps": [("unittest_floor_verify_finite.txt", ["-m", "unittest", "-v", "test_floor_verify_finite"],
                       True),
                      ("stdout.txt", ["floor_verify_finite.py", "{out}/verify_finite_out", plan], False)]}


def _fverify_one(base, idx, name):
    """One run of a pre-registered arm 12w plan (AMENDMENT-12W-SPLIT-JOBS.md): floor_verify_finite.py itself is
    not changed; the one-run plan is added to its PLANS table in memory and its main() is called as usual."""
    code = ("import sys, floor_verify_finite as f; f.PLANS[%r] = [f.PLANS[%r][%d]]; "
            "sys.exit(f.main(['floor_verify_finite.py', sys.argv[1], %r]))" % (name, base, idx, name))
    return {"need": FVERIFY_NEED + ["AMENDMENT-12W-SPLIT-JOBS.md"],
            "steps": [("unittest_floor_verify_finite.txt", ["-m", "unittest", "-v", "test_floor_verify_finite"],
                       True),
                      ("stdout.txt", ["-c", code, "{out}/verify_finite_out"], False)]}


PLANS = {
    "allbodies-half": {
        "need": ["PREREG-ALLBODIES-HALF.md", "check_allbodies_half.py", "test_allbodies_half.py"],
        "steps": [("unittest_allbodies_half.txt", ["-m", "unittest", "-v", "test_allbodies_half"], True),
                  ("stdout.txt", ["check_allbodies_half.py", "{out}/allbodies_half_results.json"], False)]},
    "arm13a3": {
        "need": ["PREREG-ARM13A3.md", "arm13a3_coupled.py", "test_arm13a3.py"],
        "steps": [("unittest_arm13a3.txt", ["-m", "unittest", "-v", "test_arm13a3"], True),
                  ("stdout.txt", ["arm13a3_coupled.py", "{out}/arm13a3_results.json"], False)]},
    "arm13b": {
        "need": ["PREREG-ARM13B.md", "arm13b_dp.py", "test_arm13b.py"],
        "steps": [("unittest_arm13b.txt", ["-m", "unittest", "-v", "test_arm13b"], True),
                  ("stdout.txt", ["arm13b_dp.py", "{out}/arm13b_out"], False)]},
    "arm13c-A": {
        "need": ["PREREG-ARM13C.md", "NOTE-ARM13C.md", "arm13c_dp.py", "test_arm13c.py"],
        "steps": [("unittest_arm13c.txt", ["-m", "unittest", "-v", "test_arm13c"], True),
                  ("stdout.txt", ["arm13c_dp.py", "{out}/arm13c_out", "A"], False)]},
    "arm13c-B": {
        "need": ["PREREG-ARM13C.md", "NOTE-ARM13C.md", "arm13c_dp.py", "test_arm13c.py"],
        "steps": [("unittest_arm13c.txt", ["-m", "unittest", "-v", "test_arm13c"], True),
                  ("stdout.txt", ["arm13c_dp.py", "{out}/arm13c_out", "B"], False)]},
    # Arm 13p (PREREG-ARM13P.md): the inradius cell charge on the two-dimensional optimum's own path; gate P0 runs
    # its tests at the same commit, then the plan (its first runs are the P1 reproductions of arm 13a3).
    "arm13p": {
        "need": P13_NEED,
        "steps": [("unittest_arm13p.txt", ["-m", "unittest", "-v", "test_arm13p"], True),
                  ("stdout.txt", ["arm13p_path.py", "{out}/arm13p_out"], False)]},
    # Arm 13q (PREREG-ARM13Q.md): the adversary's best inradius profile on the same path; gate R0 runs its tests
    # and arm 13p's at the same commit, then the sweep (gate R1 reproduces three arm 13p totals).
    "arm13q": {
        "need": Q13_NEED,
        "steps": [("unittest_arm13q.txt", ["-m", "unittest", "-v", "test_arm13q"], True),
                  ("unittest_arm13p.txt", ["-m", "unittest", "-v", "test_arm13p"], True),
                  ("stdout.txt", ["arm13q_sweep.py", "{out}/arm13q_out"], False)]},
    # Gate F0c of arm 12 (AMENDMENT-11.md): random non-radial bodies, then gate F0b again at the same commit.
    "finite-random": {
        "need": ["AMENDMENT-11.md", "test_finite_bound_random.py", "test_finite_bound_b.py", "finite_bound.py"],
        "steps": [("unittest_finite_random.txt", ["-m", "unittest", "-v", "test_finite_bound_random"], True),
                  ("unittest_finite_bound_b.txt", ["-m", "unittest", "-v", "test_finite_bound_b"], True)]},
    # Arm 10b (PREREG-COUPLED-FINE.md): the published coupled floor on finer area grids; gate G0 runs both test
    # files at the same commit, then the plan's runs.
    "coupled-fine-A": {
        "need": FINE_NEED,
        "steps": [("unittest_coupled_fine.txt", ["-m", "unittest", "-v", "test_coupled_fine"], True),
                  ("unittest_coupled_bound.txt", ["-m", "unittest", "-v", "test_coupled_bound"], True),
                  ("stdout.txt", ["coupled_fine.py", "{out}/fine_out", "A"], False)]},
    "coupled-fine-B": {
        "need": FINE_NEED,
        "steps": [("unittest_coupled_fine.txt", ["-m", "unittest", "-v", "test_coupled_fine"], True),
                  ("unittest_coupled_bound.txt", ["-m", "unittest", "-v", "test_coupled_bound"], True),
                  ("stdout.txt", ["coupled_fine.py", "{out}/fine_out", "B"], False)]},
    # Arm 10d (PREREG-COUPLED-FINER.md): the same programme on grids up to (800, 256000); gate H0 runs three test
    # files at the same commit, then the plan's runs (each plan starts with the (100, 8000) reproduction, H1).
    "coupled-finer-E": _finer("E"),
    "coupled-finer-F": _finer("F"),
    # Arm 10c (PREREG-COUPLED-SPLIT.md): the node-split charge (Lemma 7) on the published and finer grids; gate
    # G0 runs both test files at the same commit, then the plan's runs (each plan includes its S0 run).
    "coupled-split-C": {
        "need": SPLIT_NEED,
        "steps": [("unittest_coupled_split.txt", ["-m", "unittest", "-v", "test_coupled_split"], True),
                  ("unittest_coupled_bound.txt", ["-m", "unittest", "-v", "test_coupled_bound"], True),
                  ("stdout.txt", ["coupled_split.py", "{out}/split_out", "C"], False)]},
    "coupled-split-D": {
        "need": SPLIT_NEED,
        "steps": [("unittest_coupled_split.txt", ["-m", "unittest", "-v", "test_coupled_split"], True),
                  ("unittest_coupled_bound.txt", ["-m", "unittest", "-v", "test_coupled_bound"], True),
                  ("stdout.txt", ["coupled_split.py", "{out}/split_out", "D"], False)]},
    # Arm 13s (PREREG-ARM13S.md): Lemma 8, the node-split charge, in the 3D programmes. Plan A: gate M0, then 13b A
    # (gate M3 reproduces the graded pilot value) and 13c A; plan B: gate M0, then 13c B.
    "arm13s-A": {
        "need": S13_NEED,
        "steps": [("unittest_arm13s.txt", ["-m", "unittest", "-v", "test_arm13s"], True),
                  ("stdout_13b_A.txt", ["arm13s_split.py", "{out}/s_out", "13b", "A"], False),
                  ("stdout_13c_A.txt", ["arm13s_split.py", "{out}/s_out", "13c", "A"], False)]},
    "arm13s-B": {
        "need": S13_NEED,
        "steps": [("unittest_arm13s.txt", ["-m", "unittest", "-v", "test_arm13s"], True),
                  ("stdout_13c_B.txt", ["arm13s_split.py", "{out}/s_out", "13c", "B"], False)]},
    # Arm 10v (PREREG-FLOOR-VERIFY.md): the published floor re-evaluated with directed rounding by a second
    # programme; gate V0 runs its tests at the same commit, then plan V.
    "floor-verify": {
        "need": VERIFY_NEED,
        "steps": [("unittest_floor_verify.txt", ["-m", "unittest", "-v", "test_floor_verify"], True),
                  ("stdout.txt", ["floor_verify.py", "{out}/verify_out", "V"], False)]},
    # Arm 10w (PREREG-FLOOR-VERIFY-SPLIT.md): the node-split floor (1.459 / 1.440) re-evaluated with directed
    # rounding; gate W0 runs its tests at the same commit, then plan W (its first run is S0).
    "floor-verify-split": {
        "need": VERIFY_SPLIT_NEED,
        "steps": [("unittest_floor_verify_split.txt", ["-m", "unittest", "-v", "test_floor_verify_split"], True),
                  ("stdout.txt", ["floor_verify_split.py", "{out}/verify_split_out", "W"], False)]},
    # Arm 12s (PREREG-FINITE-SPLIT.md): the finite-height floors with the node-split charge (Lemma F7); gate Z0
    # runs its tests at the same commit, then the plan (plan A starts with the X1 reproduction of arm 12).
    "finite-split-A": _fsplit("A"),
    "finite-split-B": _fsplit("B"),
    # Arm 12w (PREREG-FLOOR-VERIFY-FINITE.md): the finite-height floors re-evaluated with directed rounding; gate
    # Y0 runs its tests at the same commit, then plan E (elementary floors, S1, X1), B1 or B2 (Bogosel floors).
    "finite-verify-E": _fverify("E"),
    "finite-verify-B1": _fverify("B1"),
    "finite-verify-B2": _fverify("B2"),
    # The same runs one at a time (AMENDMENT-12W-SPLIT-JOBS.md: the B1 and B2 jobs were cut off from outside).
    "finite-verify-B1b": _fverify_one("B1", 1, "B1b"),     # Bogosel (200, 16000), M = 1
    "finite-verify-B2a": _fverify_one("B2", 0, "B2a"),     # Bogosel (200, 16000), M = 1.5
    "finite-verify-B2b": _fverify_one("B2", 1, "B2b"),     # Bogosel (200, 16000), M = 3
}


def get(url, timeout=120):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def fetch(need, tries=13, wait_s=300):
    """(sha, tarball bytes) of main once every needed file is present."""
    last = None
    for i in range(tries):
        try:
            sha = json.loads(get("https://api.github.com/repos/%s/commits/main" % REPO).decode())["sha"]
            data = get("https://codeload.github.com/%s/tar.gz/%s" % (REPO, sha))
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
                names = set("/".join(n.split("/")[1:]) for n in tf.getnames() if n != "pax_global_header")
            missing = [f for f in need if f not in names]
            if not missing:
                return sha, data
            last = "missing %s at %s" % (missing, sha)
        except Exception as exc:          # network hiccup: retry
            last = "fetch error: %r" % (exc,)
        print("WAIT try %d: %s" % (i + 1, last))
        sys.stdout.flush()
        if i + 1 < tries:
            time.sleep(wait_s)
    raise SystemExit("GAVE UP: " + str(last))


def main(argv):
    if len(argv) < 3 or argv[1] not in PLANS:
        print("usage: run_from_repo.py PLAN OUT_DIR; plans: %s" % ", ".join(sorted(PLANS)))
        return 2
    plan, out = PLANS[argv[1]], argv[2]
    os.makedirs(out, exist_ok=True)
    sha, data = fetch(plan["need"])
    with tempfile.TemporaryDirectory(prefix="ntb-") as tmp:
        return run_plan(argv[1], plan, out, sha, data, tmp)


def run_plan(name, plan, out, sha, data, tmp):
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
        tops = set(n.split("/")[0] for n in tf.getnames() if n != "pax_global_header")
        if len(tops) != 1:
            raise SystemExit("unexpected tarball layout: %s" % sorted(tops)[:5])
        top = tops.pop()
        if hasattr(tarfile, "data_filter"):
            tf.extractall(tmp, filter="data")
        else:
            tf.extractall(tmp)
    repo = os.path.join(tmp, top)
    with open(os.path.join(out, "COMMIT.txt"), "w") as fh:
        fh.write(sha + "\n")
    with open(os.path.join(out, "sha256.txt"), "w") as fh:
        for f in sorted(os.listdir(repo)):
            if f.endswith(".py"):
                with open(os.path.join(repo, f), "rb") as g:
                    fh.write("%s %s\n" % (hashlib.sha256(g.read()).hexdigest(), f))
    print("COMMIT %s plan=%s python=%s" % (sha, name, sys.version.split()[0]))
    sys.stdout.flush()
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    codes = {}
    for fname, args, merge in plan["steps"]:
        args = [a.replace("{out}", out) for a in args]
        t0 = time.time()
        with open(os.path.join(out, fname), "w") as fo:
            if merge:
                rc = subprocess.call([sys.executable] + args, cwd=repo, env=env, stdout=fo, stderr=subprocess.STDOUT)
            else:
                with open(os.path.join(out, fname[:-4] + "_stderr.txt"), "w") as fe:
                    rc = subprocess.call([sys.executable] + args, cwd=repo, env=env, stdout=fo, stderr=fe)
        codes[fname] = rc
        print("STEP %s exit=%d seconds=%.0f" % (" ".join(args)[:300], rc, time.time() - t0))
        with open(os.path.join(out, fname)) as fh:
            for line in fh:
                if line.startswith(KEYS) or " ... FAIL" in line or " ... ERROR" in line:
                    print(line.rstrip()[:2000])
        sys.stdout.flush()
        with open(os.path.join(out, "runner_exit_codes.json"), "w") as fh:
            json.dump({"commit": sha, "plan": name, "exit_codes": codes}, fh, indent=1)
    return 0 if all(c == 0 for c in codes.values()) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
