# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Second-machine repeat of the arm 7f certificate (pre-registered in PREREG-ARM7G.md, section R).

recert7e.py (tag v0.9.24, job7f/) with the arm 7f record in place of the arm 7e one. Fetches the unchanged code
of commit 710b81e and the published record body (results7f/runs/push7f-b.json), then runs certify.certify on its
dihedral images and exact_hull at 60 and 90 digits, as arm 7f did on the Dell. Pass (R1): the certified interval
[lo, hi] is string-identical to the published one. R2: the exact value agrees with the published exact value to
1e-40.

Usage: python recert7f.py --out OUT
"""
import argparse
import json
import os
import sys
import tempfile
import time
from fractions import Fraction

import arm7g as A


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    res = {"study": "arm 7f certificate repeated on a second machine (PREREG-ARM7G.md, section R)",
           "code_commit": A.CODE_COMMIT, "state_ref": A.STATE_REF, "state_path": A.STATE_PATH,
           "python": sys.version.split()[0], "versions": A.installed_versions()}
    path = os.path.join(out, "recert7f_results.json")

    def save():
        with open(path, "w") as fh:
            json.dump(res, fh, indent=1, default=str)

    A.say("RUN versions %s" % json.dumps(res["versions"]))
    with tempfile.TemporaryDirectory(prefix="ntb7f-recert-") as tmp:
        repo, missing = A.fetch_code(tmp, out)
        state = A.fetch_state()
        problems = A.check_state(state) + ["missing code file %s" % f for f in missing]
        res["R0"] = {"pass": not problems, "problems": problems}
        A.say("CHECK R0 pass=%s problems=%s" % (not problems, problems))
        save()
        if problems:
            A.say("OUTCOME gate-failed R0")
            return 1
        sys.path.insert(0, repo)
        import certify as ce
        import exact_hull as eh
        import job_push as jp
        t0 = time.time()
        c = ce.certify(eh.dihedral_images(state["best_params"], 2))
        c.pop("lo_frac", None)
        c.pop("hi_frac", None)
        c["seconds"] = round(time.time() - t0, 1)
        res["certify"] = c
        save()
        r1 = c.get("lo") == A.RECORD_LO and c.get("hi") == A.RECORD_HI
        A.say("RUN certify lo=%s hi=%s seconds=%s max_height_le_1=%s" % (c.get("lo"), c.get("hi"), c["seconds"],
                                                                         c.get("max_height_le_1")))
        A.say("GATE R1 interval identical to the published arm 7f interval: %s" % r1)
        ex = jp.exact_check(state["best_params"], 2)
        res["exact"] = {k: ex.get(k) for k in ("value_str", "value_float", "precision_diff_float", "same_structure",
                                                "max_support_violation", "max_height", "max_radius", "seconds")}
        pub = (state.get("exact") or {}).get("value_str")
        r2 = None
        if ex.get("value_str") and pub:
            r2 = abs(Fraction(ex["value_str"]) - Fraction(pub)) <= Fraction(1, 10 ** 40)
        res["R1"], res["R2"] = r1, r2
        A.say("RUN exact value=%s published=%s seconds=%s" % (ex.get("value_str"), pub, ex.get("seconds")))
        A.say("GATE R2 exact value within 1e-40 of the published one: %s" % r2)
        res["outcome"] = "repeated" if (r1 and r2) else "differs"
        save()
        A.say("OUTCOME %s" % res["outcome"])
        A.say("SUMMARY " + json.dumps({"R0": True, "R1": r1, "R2": r2, "certify_seconds": c["seconds"],
                                       "exact_seconds": ex.get("seconds")}))
        return 0 if (r1 and r2) else 2


if __name__ == "__main__":
    sys.exit(main())
