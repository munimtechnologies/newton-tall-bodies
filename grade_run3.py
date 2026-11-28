# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Grade the AMENDMENT-3 rerun under AMENDMENT-4.md, mechanically, from the stored files.

Reads (read-only):
  B/results3/newton-conefix-v2/conefix_results.json   arm 3 (C1, C2, C4; in-job C0, C3)
  B/results3/newton-straddle-v1/straddle_results.json arm 4 (S1, S2, S4; in-job S0, S3)
  B/results3/newton-lz-v1/summary.json                arm 2 (its own grading block)
  B/results3/newton-tall-v1/summary.json              arm 1 (its own grading block)
  --amend  .../amend2_results.json                    C0', S0', C3', S3', S4', reproductions

Writes --out (JSON, with the sha256 of every input) and prints a compact table that ends in
one line starting with SUMMARY. Pure standard library.

Usage: python grade_run3.py --b ~/mv2-jobs/newton-2026-11-27 \
           --amend results4/amend2-long/amend2_results.json --out results4/grade_run3.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os


def load(path):
    if not path or not os.path.exists(path):
        return None, None
    raw = open(path, "rb").read()
    try:
        return json.loads(raw.decode("utf-8")), hashlib.sha256(raw).hexdigest()
    except Exception as exc:  # unreadable file: graded as missing
        return {"_unreadable": repr(exc)}, hashlib.sha256(raw).hexdigest()


def verdict(block, key="verdict"):
    if not isinstance(block, dict):
        return None
    return block.get(key)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--b", default=os.path.expanduser("~/mv2-jobs/newton-2026-11-27"))
    ap.add_argument("--amend", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    R3 = os.path.join(args.b, "results3")
    paths = {"arm3": os.path.join(R3, "newton-conefix-v2", "conefix_results.json"),
             "arm4": os.path.join(R3, "newton-straddle-v1", "straddle_results.json"),
             "arm2": os.path.join(R3, "newton-lz-v1", "summary.json"),
             "arm1": os.path.join(R3, "newton-tall-v1", "summary.json"),
             "amend": args.amend}
    D, H = {}, {}
    for k, p in paths.items():
        D[k], H[k] = load(p)
    G = {"study": "newton-tall-bodies, AMENDMENT-3 rerun graded under AMENDMENT-4.md",
         "inputs": {k: {"path": paths[k], "sha256": H[k], "present": D[k] is not None} for k in paths}}
    lines = []

    # ---------------- amendment-2 regrade (C0', S0', C3', S3', S4') ----------------
    am = D["amend"] or {}
    ag = am.get("grading") or {}
    G["amend_complete"] = bool(ag)
    G["amend_stages_done"] = am.get("stages_done")
    prime = {k: ag.get(k) for k in ("C0_prime", "S0_prime", "C3_prime", "S3_prime", "S4_prime")}
    G["prime"] = prime
    c1r = (am.get("conefix") or {}).get("C1_reproduction") or {}
    s2r = (am.get("straddle") or {}).get("S2_reproduction") or {}
    s4r = (am.get("straddle") or {}).get("S4_reproduction") or {}
    G["reproduction"] = {"C1": c1r, "S2": s2r, "S4": s4r}

    # ---------------- arm 3 ----------------
    a3 = D["arm3"] or {}
    g3 = a3.get("grading") or {}
    J_LZ = fnum((a3.get("reference") or {}).get("J_LZ")) or 2.140225047120
    c1 = g3.get("C1_rigorous_improvement") or {}
    c2 = g3.get("C2_size_at_least_1e-6") or {}
    c3 = g3.get("C3_independent_checks") or {}
    c4 = g3.get("C4_exploratory_n_dependence") or {}
    C1 = verdict(c1)
    if c1r and not (c1r.get("mp50_equal") and c1r.get("upper_equal")):
        # AMENDMENT-2: grade on the recomputed values
        C1 = "pass" if (c1r.get("upper_negative_now") and c1r.get("checks_ok_now")) else "fail"
        G["C1_graded_on_recomputed"] = True
    C2 = verdict(c2)
    if G.get("C1_graded_on_recomputed"):
        fu = fnum(c1r.get("four_dJ_upper_now"))
        C2 = "pass" if (C1 == "pass" and fu is not None and fu <= -1e-6
                        and (fnum(c2.get("four_dJ")) or 0) <= -1e-6) else "fail"
    C3_job = verdict(c3)
    agree3 = (C3_job == prime["C3_prime"])
    arm3_record = bool(C1 == "pass" and prime["C0_prime"] == "pass" and prime["C3_prime"] == "pass"
                       and agree3)
    G["arm3"] = {"C0_in_job": verdict(g3.get("C0_tests")), "C1": C1, "C2": C2,
                 "C3_in_job": C3_job, "C3_prime": prime["C3_prime"], "C3_agree": agree3,
                 "best_n": c1.get("n"), "four_dJ": c2.get("four_dJ"),
                 "four_dJ_upper": c2.get("four_dJ_upper"), "J_new": c1.get("J_new"),
                 "C4_series": c4.get("series"), "C4_rigorous_upper_series": c4.get("rigorous_upper_series"),
                 "C4_monotone": c4.get("monotone"), "C4_aitken_limit_dJ": c4.get("aitken_limit_dJ"),
                 "record": arm3_record}

    # ---------------- arm 4 ----------------
    a4 = D["arm4"] or {}
    g4 = a4.get("grading") or {}
    s2 = g4.get("S2_straddle_rigorous_gain") or {}
    s3 = g4.get("S3_straddle_cross_checks") or {}
    s4 = g4.get("S4_combined") or {}
    S2 = verdict(s2)
    if s2r and not (s2r.get("mp50_equal") and s2r.get("upper_equal")):
        up = fnum(s2r.get("dJ_upper_now"))
        S2 = "pass" if (up is not None and 2 * up <= -1e-6 and s2r.get("checks_ok_now")) else "fail"
        G["S2_graded_on_recomputed"] = True
    S4 = verdict(s4)
    if s4r and not s4r.get("equal"):
        up = fnum(s4r.get("total_upper_now"))
        S4 = "pass" if (up is not None and up <= -1e-6 and s4r.get("checks_ok_now")
                        and s4.get("newton_hull_ok") and s4.get("verify_poly_ok")) else "fail"
        G["S4_graded_on_recomputed"] = True
    S3_job = verdict(s3)
    S4_job_checks = "pass" if (s4.get("newton_hull_ok") and s4.get("verify_poly_ok")) else ("fail" if s4 else None)
    agree_s3 = (S3_job == prime["S3_prime"])
    agree_s4 = (S4_job_checks == prime["S4_prime"]) if prime["S4_prime"] is not None else (S4_job_checks is None)
    straddle_record = bool(prime["S0_prime"] == "pass" and S2 == "pass" and prime["S3_prime"] == "pass"
                           and agree_s3)
    combined_record = bool(prime["S0_prime"] == "pass" and S4 == "pass" and prime["S4_prime"] == "pass"
                           and agree_s4)
    G["arm4"] = {"S0_in_job": verdict(g4.get("S0_tests")), "S1": verdict(g4.get("S1_expansion")),
                 "S2": S2, "S3_in_job": S3_job, "S3_prime": prime["S3_prime"], "S3_agree": agree_s3,
                 "S4": S4, "S4_in_job_checks": S4_job_checks, "S4_prime": prime["S4_prime"],
                 "S4_agree": agree_s4,
                 "two_dJ": s2.get("two_dJ"), "two_dJ_upper": s2.get("two_dJ_upper"),
                 "straddle_J_new": s2.get("J_new"), "d": s2.get("d"), "y": s2.get("y"),
                 "combined_n": s4.get("n"), "total": s4.get("total"), "total_upper": s4.get("total_upper"),
                 "four_dJ_chain": s4.get("four_dJ_chain"), "two_dJ_straddle": s4.get("two_dJ_straddle"),
                 "combined_J_new": s4.get("J_new"), "S4_series": s4.get("series"),
                 "straddle_record": straddle_record, "combined_record": combined_record}

    # ---------------- arms 1 and 2: their own grading blocks ----------------
    for arm in ("arm1", "arm2"):
        d = D[arm] or {}
        gb = d.get("grading") or {}
        G[arm] = {"present": D[arm] is not None,
                  "verdicts": {k: (v.get("verdict") if isinstance(v, dict) else v) for k, v in gb.items()},
                  "unittest": d.get("unittest")}

    # ---------------- headline ----------------
    cands = []
    if arm3_record:
        cands.append(("arm3_chain", fnum(c1.get("J_new")), J_LZ + (fnum(c2.get("four_dJ_upper")) or 0)))
    if straddle_record:
        cands.append(("arm4_straddle", fnum(s2.get("J_new")), J_LZ + (fnum(s2.get("two_dJ_upper")) or 0)))
    if combined_record:
        cands.append(("arm4_combined", fnum(s4.get("J_new")), J_LZ + (fnum(s4.get("total_upper")) or 0)))
    cands = [c for c in cands if c[1] is not None]
    best = min(cands, key=lambda c: c[1]) if cands else None
    G["headline"] = {"record_claimable": best is not None,
                     "best": ({"route": best[0], "J_new": best[1], "J_upper_rel_LZ": best[2]} if best else None),
                     "J_LZ": J_LZ,
                     "note": "A record also needs a fresh scoop check; no human expert has checked this."}

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(G, fh, indent=1, default=str)

    # ---------------- compact print ----------------
    def fmt(x, f=".6e"):
        v = fnum(x)
        return "-" if v is None else format(v, f)

    for k in paths:
        lines.append(f"IN {k} present={G['inputs'][k]['present']} sha={str(H[k])[:16]}")
    lines.append(f"AM complete={G['amend_complete']} stages={am.get('stages_done')} " +
                 " ".join(f"{k}={v}" for k, v in prime.items()))
    lines.append(f"RP C1 mp50_eq={c1r.get('mp50_equal')} up_eq={c1r.get('upper_equal')} "
                 f"S2 mp50_eq={s2r.get('mp50_equal')} up_eq={s2r.get('upper_equal')} S4 eq={s4r.get('equal')}")
    A3 = G["arm3"]
    lines.append(f"A3 C0job={A3['C0_in_job']} C1={C1} C2={C2} C3job={C3_job} C3'={prime['C3_prime']} "
                 f"n={A3['best_n']} 4dJ={fmt(A3['four_dJ'])} 4dJ_up={fmt(A3['four_dJ_upper'])} "
                 f"J={fmt(A3['J_new'], '.12f')}")
    for n, v in (A3["C4_series"] or []):
        lines.append(f"A3S n={n} 4dJ={fmt(4 * fnum(v) if fnum(v) is not None else None)}")
    A4 = G["arm4"]
    lines.append(f"A4 S0job={A4['S0_in_job']} S1={A4['S1']} S2={S2} S3job={S3_job} S3'={prime['S3_prime']} "
                 f"2dJs={fmt(A4['two_dJ'])} 2dJs_up={fmt(A4['two_dJ_upper'])} d={fmt(A4['d'], '.5f')} "
                 f"y={fmt(A4['y'], '.5f')}")
    lines.append(f"A4C S4={S4} S4job={S4_job_checks} S4'={prime['S4_prime']} n={A4['combined_n']} "
                 f"total={fmt(A4['total'])} up={fmt(A4['total_upper'])} chain={fmt(A4['four_dJ_chain'])} "
                 f"strad={fmt(A4['two_dJ_straddle'])} J={fmt(A4['combined_J_new'], '.12f')}")
    for n, v in (A4["S4_series"] or []):
        lines.append(f"A4S n={n} total={fmt(v)}")
    for arm in ("arm1", "arm2"):
        lines.append(f"{arm.upper()} present={G[arm]['present']} " +
                     " ".join(f"{k}={v}" for k, v in G[arm]["verdicts"].items()))
    for ln in lines:
        print(ln)
    hb = G["headline"]["best"]
    summary = {"record": G["headline"]["record_claimable"],
               "route": hb["route"] if hb else None,
               "J_new": round(hb["J_new"], 13) if hb else None,
               "J_minus_LZ_upper": (hb["J_upper_rel_LZ"] - J_LZ) if hb else None,
               "arm3": [C1, C2, prime["C0_prime"], prime["C3_prime"], agree3],
               "arm4_straddle": [S2, prime["S0_prime"], prime["S3_prime"], agree_s3],
               "arm4_combined": [S4, prime["S4_prime"], agree_s4],
               "amend_complete": G["amend_complete"]}
    print("SUMMARY " + json.dumps(summary, default=str))


if __name__ == "__main__":
    main()
