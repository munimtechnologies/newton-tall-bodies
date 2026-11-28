# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Grade ADDENDUM-THRESHOLD-2.md (T4, P7a-c) from an existing threshold_results.json.

Read-only on the results file. Writes the grade JSON (--out) and a compact T2/T3 table next
to it (<out>.t2_table.txt), and prints a short summary.

Usage: python grade_threshold2.py --results results-threshold/threshold_results.json \
           --out results-grade2/grade2.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os

import regime4 as r4


def _near(x, y):
    return abs(float(x) - float(y)) < 1e-9


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    raw = open(args.results, "rb").read()
    R = json.loads(raw.decode("utf-8"))
    A_CRIT = float(R.get("A_CRIT", r4.A_CRIT))
    Fv, ts, ss = r4.F_star()
    g = {"study": "newton-tall-bodies arm 5, ADDENDUM-THRESHOLD-2.md",
         "results_file": args.results,
         "results_sha256": hashlib.sha256(raw).hexdigest(),
         "F_star": Fv, "t_star": ts, "s_star": ss}

    # T4: the d^4 coefficient against the job's fitted next coefficient
    t4_rows, t4_ok, worst = [], True, 0.0
    for row in R.get("T3", {}).get("rows", []):
        a, lam, kap = row["a"], row["lambda"], row["next_coefficient_fitted"]
        pred = r4.f4_coef(lam, a)
        tol = 2e-3 * abs(pred) + 5e-4
        ok = abs(kap - pred) <= tol
        t4_ok = t4_ok and ok
        worst = max(worst, abs(kap - pred) / tol)
        t4_rows.append({"a": a, "lambda": lam, "kappa_fitted": kap, "f4_predicted": pred,
                        "K_fitted": row.get("K_fitted"), "pass": bool(ok)})
    if len(t4_rows) != 20:
        t4_ok = False
    g["T4"] = {"verdict": "pass" if t4_ok else "fail", "n_rows": len(t4_rows),
               "worst_error_over_tolerance": worst, "rows": t4_rows,
               "rule": "|kappa - f4(lambda)| <= 2e-3 |f4| + 5e-4 for all 20 T3 rows"}

    # T2 table and the threshold law
    t2 = []
    for r in R.get("T2", []):
        a = float(r["a"])
        eps = 1 - 3 * a * a
        rec = {"a": a, "eps": eps, "rigorous_gain": bool(r.get("rigorous_gain"))}
        b = r.get("best")
        if b is None:
            rec["error"] = True
            t2.append(rec)
            continue
        dJ = float(b.get("dJ_mp50", b.get("dJ_float")))
        rec.update({"best_dJ": dJ, "d": b["d"], "delta": b["delta"],
                    "lambda_at_best": b.get("lambda_at_best"),
                    "two_dJ_upper": r.get("two_dJ_upper")})
        if eps > 0:
            lawv = Fv * eps ** 4
            rec.update({"law": lawv, "ratio": dJ / lawv,
                        "delta_over_eps": b["delta"] / eps, "d_over_eps": b["d"] / eps})
        t2.append(rec)
    g["T2_table"] = t2

    def row_at(x):
        for rec in t2:
            if _near(rec["a"], x) and "best_dJ" in rec:
                return rec
        return None

    lo, mid, wide = row_at(A_CRIT - 0.002), row_at(0.575), row_at(0.570)
    p7a = [rec for rec in (lo, mid) if rec is not None]
    g["P7a"] = {"rows": [{"a": rec["a"], "ratio": rec.get("ratio")} for rec in p7a],
                "true": bool(len(p7a) == 2 and all(rec.get("ratio") is not None
                                                   and 0.90 <= rec["ratio"] <= 1.10 for rec in p7a))}
    slope = None
    if lo and wide and lo["best_dJ"] < 0 and wide["best_dJ"] < 0:
        slope = math.log(wide["best_dJ"] / lo["best_dJ"]) / math.log(wide["eps"] / lo["eps"])
    g["P7b"] = {"slope": slope, "true": bool(slope is not None and 3.7 <= slope <= 4.3)}
    if lo and "delta_over_eps" in lo:
        g["P7c"] = {"delta_over_eps": lo["delta_over_eps"], "d_over_eps": lo["d_over_eps"],
                    "true": bool(0.19 <= lo["delta_over_eps"] <= 0.32
                                 and 0.17 <= lo["d_over_eps"] <= 0.29)}
    else:
        g["P7c"] = {"true": False, "missing": True}

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(g, fh, indent=1)
    with open(args.out + ".t2_table.txt", "w") as fh:
        fh.write("T2 a eps best_dJ ratio_to_law d delta lambda_at_best rigorous_gain\n")
        for rec in t2:
            if "best_dJ" not in rec:
                fh.write(f"T2 {rec['a']:.6f} error\n")
                continue
            ratio = rec.get("ratio")
            fh.write(f"T2 {rec['a']:.6f} {rec['eps']:+.5f} {rec['best_dJ']:+.6e} "
                     f"{(f'{ratio:.4f}' if ratio is not None else '-')} {rec['d']:.6f} "
                     f"{rec['delta']:.6e} {rec['lambda_at_best'] if rec['lambda_at_best'] is None else format(rec['lambda_at_best'], '.4g')} "
                     f"{rec['rigorous_gain']}\n")
        for row in t4_rows:
            fh.write(f"T4 a={row['a']:.6f} lambda={row['lambda']:g} kappa={row['kappa_fitted']:+.6e} "
                     f"f4={row['f4_predicted']:+.6e} pass={row['pass']}\n")
    summary = {"results_sha256": g["results_sha256"][:16], "F_star": round(Fv, 8),
               "t_star": round(ts, 5), "s_star": round(ss, 5),
               "T4": g["T4"]["verdict"], "T4_worst_err_over_tol": round(worst, 4),
               "P7a": g["P7a"], "P7b": g["P7b"], "P7c": g["P7c"]}
    print(json.dumps(summary, indent=None))


if __name__ == "__main__":
    main()
