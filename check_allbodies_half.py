#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""All-bodies cost of the ceiling path (NOTE-ALLBODIES-HALF.md, PREREG-ALLBODIES-HALF.md).

Along the path A = pi(1 - t), P = pi(2 - t), w = pi that caps every (A, P, w) programme at pi/2, the per-height
inradius cost C_t of NOTE-ARM11-INRADIUS.md (computed by check_inradius_note.relaxed_cost) is valid for EVERY body
at heights t < 1/2 (Lemma H). Above 1/2 only the Hoelder/Jensen cost pi/(2 - t)^2 is used. This script computes

    C_H = int_0^(1/2) C_t dt + pi/3

by midpoint quadrature at three resolutions, together with the C0 split int_(1/2)^1 C_t dt and the share of the
inradius gain that lies below 1/2. A plain quadrature (no margin), like check_inradius_note.py: a diagnostic of
the method, not a floor.

Pure Python (math only). Usage: python check_allbodies_half.py [out.json]
"""
import json
import math
import sys

import check_inradius_note as C

PI = math.pi
HALF = 0.5
RESOLUTIONS = (100, 200, 400)      # midpoints per half interval
SIMPSON_N = 1000                   # as check_inradius_note.main
C0_TOTAL_800 = 1.6727101117644307  # relaxed_total at N = 800 (results-inradius, GRADE-INRADIUS.md)


def mid_int(f, a, b, n):
    """Midpoint rule with n cells on [a, b]."""
    step = (b - a) / n
    return step * sum(f(a + (k + 0.5) * step) for k in range(n))


def relaxed(t, n=SIMPSON_N):
    return C.relaxed_cost(t, n)[0]


def split(n, simpson_n=SIMPSON_N):
    """(int_0^1/2 C_t, int_1/2^1 C_t) with n midpoints on each half."""
    f = lambda t: relaxed(t, simpson_n)
    return mid_int(f, 0.0, HALF, n), mid_int(f, HALF, 1.0, n)


def main(argv):
    lower_h_exact = PI / 6.0          # int_0^1/2 pi/(2 - t)^2 dt
    upper_h_exact = PI / 3.0          # int_1/2^1 pi/(2 - t)^2 dt
    rows = {}
    for n in RESOLUTIONS:
        lo, up = split(n)
        rows[n] = {"lower_relaxed": lo, "upper_relaxed": up, "c0_total": lo + up, "allbodies_total": lo + upper_h_exact,
                   "gain_lower": lo - lower_h_exact, "gain_upper": up - upper_h_exact}
        r = rows[n]
        print("SPLIT n=%d lower_relaxed=%.9f upper_relaxed=%.9f c0_total=%.9f allbodies_total=%.9f gain_lower=%.9f "
              "gain_upper=%.9f" % (n, lo, up, r["c0_total"], r["allbodies_total"], r["gain_lower"], r["gain_upper"]))
    best = rows[RESOLUTIONS[-1]]
    share = best["gain_lower"] / (best["gain_lower"] + best["gain_upper"])
    lo_h = mid_int(C.holder_cost, 0.0, HALF, 400)
    up_h = mid_int(C.holder_cost, HALF, 1.0, 400)
    print("HOELDER lower=%.9f (pi/6=%.9f) upper=%.9f (pi/3=%.9f)" % (lo_h, lower_h_exact, up_h, upper_h_exact))
    n1, n2 = RESOLUTIONS[-2], RESOLUTIONS[-1]
    gates = {
        "H1_resolution_lower_200_vs_400_within_1e-5_rel":
            abs(rows[n1]["lower_relaxed"] - rows[n2]["lower_relaxed"]) <= 1e-5 * abs(rows[n2]["lower_relaxed"]),
        "H2_c0_total_matches_grade_inradius_within_1e-5_rel":
            abs(best["c0_total"] - C0_TOTAL_800) <= 1e-5 * C0_TOTAL_800,
    }
    preds = {
        "PH1_allbodies_total_in_1_640_1_657": 1.640 <= best["allbodies_total"] <= 1.657,
        "PH2_gain_lower_at_least_0_07": best["gain_lower"] >= 0.07,
        "PH3_allbodies_total_above_pi_over_2": best["allbodies_total"] > PI / 2.0,
        "PH4_share_below_half_in_0_70_0_85": 0.70 <= share <= 0.85,
    }
    summary = {"allbodies_total": best["allbodies_total"], "c0_total": best["c0_total"],
               "gain_lower": best["gain_lower"], "gain_upper": best["gain_upper"], "share_below_half": share,
               "pi_over_2": PI / 2.0, "gates": gates, "predictions": preds}
    out = {"rows": {str(k): v for k, v in rows.items()}, "hoelder_numeric": {"lower": lo_h, "upper": up_h},
           "summary": summary}
    if len(argv) > 1:
        with open(argv[1], "w") as fh:
            json.dump(out, fh, indent=1)
    print("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
