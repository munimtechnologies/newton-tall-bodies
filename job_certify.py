# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 8 (AMENDMENT-7.md): rigorous interval enclosures of J_inf for the record bodies.

Usage:
  python job_certify.py --out-dir OUT [--root LOCAL_REPO_COPY]
Without --root the body files and results6/exact_results.json are downloaded from the public
repository (github.com/munimtechnologies/newton-tall-bodies, branch main) and their sha256 is
recorded. Writes OUT/certify_results.json after every stage and OUT/unittest_certify.txt.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import time
import traceback
import unittest
import urllib.request

LZ = "2.140225047120"
RECORD_MARGIN = "0.000001"
RAW = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/main/"
BODIES = [("lz-free-s0", "arm2", "results3/newton-lz-v1/runs/lz-free-s0.json"),
          ("lz-free-s1", "arm2", "results3/newton-lz-v1/runs/lz-free-s1.json"),
          ("jinf-k2-s2", "arm1", "results3/newton-tall-v1/runs/jinf-k2-s2.json"),
          ("jinf-k2-s0", "arm1", "results3/newton-tall-v1/runs/jinf-k2-s0.json"),
          ("jinf-k1-s0", "arm1", "results3/newton-tall-v1/runs/jinf-k1-s0.json")]
R6 = "results6/exact_results.json"


def dump(path, obj):
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, indent=1, default=str)
    os.replace(path + ".tmp", path)


def fetch(rel, local_root):
    if local_root:
        data = open(os.path.join(local_root, rel), "rb").read()
    else:
        with urllib.request.urlopen(RAW + rel, timeout=60) as r:
            data = r.read()
    return json.loads(data.decode()), hashlib.sha256(data).hexdigest()


def run_tests(out_dir):
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(["test_certify"])
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out_dir, "unittest_certify.txt"), "w") as fh:
        fh.write(buf.getvalue())
    return {"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
            "skipped": len(res.skipped), "ok_no_skips": bool(res.wasSuccessful() and not res.skipped)}


def main():
    from fractions import Fraction

    import certify as ce
    import exact_hull as eh

    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--root", default="", help="local copy of the repository instead of downloading")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    path = os.path.join(args.out_dir, "certify_results.json")
    T0 = time.time()
    lz = Fraction(LZ)
    bar = lz - Fraction(RECORD_MARGIN)
    out = {"study": "newton-tall-bodies arm 8, pre-registered in AMENDMENT-7.md",
           "rules": {"J_LZ": LZ, "record_margin": RECORD_MARGIN, "digits": ce.DIGITS,
                     "iv_dps": ce.IV_DPS, "delta": ce.DELTA}}
    out["K0_tests"] = run_tests(args.out_dir)
    dump(path, out)
    print("K0", out["K0_tests"], flush=True)

    r6, r6_sha = fetch(R6, args.root)
    out["inputs"] = {R6: r6_sha}
    out["bodies"] = {}
    for name, arm, rel in BODIES:
        t0 = time.time()
        try:
            rec, sha = fetch(rel, args.root)
            out["inputs"][rel] = sha
            k = int(rec.get("k", 2))
            pts = eh.dihedral_images(rec["best_params"], k)
            r = ce.certify(pts)
            lo, hi = r.pop("lo_frac"), r.pop("hi_frac")
            res = dict(r)
            res.update({"arm": arm, "k": k, "stored_value": rec.get("best_value"),
                        "below_lz_by_margin": hi <= bar,
                        "admissible": r["max_height_le_1"],
                        "lz_minus_hi": float(lz - hi)})
            a6 = r6.get("bodies", {}).get(name, {}).get("value_str")
            if a6:
                v6 = Fraction(a6)
                mid = (lo + hi) / 2
                res["arm6_value_str"] = a6
                res["arm6_inside"] = lo <= v6 <= hi
                res["arm6_minus_mid"] = float(v6 - mid)
            res["verdict"] = "certified" if (res["below_lz_by_margin"] and res["admissible"]) else "not-certified"
        except Exception as exc:
            res = {"arm": arm, "error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc(),
                   "verdict": "error"}
        res["seconds"] = round(time.time() - t0, 1)
        out["bodies"][name] = res
        dump(path, out)
        print("BODY", name, res.get("lo", res.get("error")), res.get("hi", ""), res.get("width", ""),
              res.get("arm6_minus_mid", ""), res["verdict"], flush=True)

    b = out["bodies"]
    k0 = out["K0_tests"]["ok_no_skips"]
    g = {
        "K0": "pass" if k0 else "fail",
        "K1_arm2_best": "pass" if (k0 and b["lz-free-s0"].get("verdict") == "certified") else "fail",
        "K2_arm1_best": "pass" if (k0 and b["jinf-k2-s2"].get("verdict") == "certified") else "fail",
        "P8a_all_certify": all(v.get("verdict") == "certified" for v in b.values()),
        "P8b_width_lt_1e-35": all(isinstance(v.get("width"), float) and v["width"] < 1e-35 for v in b.values()),
        "P8c_lz_free_shift": {n: (isinstance(b[n].get("arm6_minus_mid"), float)
                                  and 1e-25 < abs(b[n]["arm6_minus_mid"]) < 1e-13)
                              for n in ("lz-free-s0", "lz-free-s1")},
        "P8d_jinf_match": {n: (isinstance(b[n].get("arm6_minus_mid"), float)
                               and abs(b[n]["arm6_minus_mid"]) <= 1e-40)
                           for n in ("jinf-k2-s2", "jinf-k2-s0", "jinf-k1-s0")},
    }
    out["grading"] = g
    out["elapsed_s"] = round(time.time() - T0, 1)
    dump(path, out)
    print("SUMMARY " + json.dumps(g), flush=True)


if __name__ == "__main__":
    main()
