# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Rigorous lower bounds on min J_inf for Newton's problem at infinite height (LOWER-BOUND.md).

J_inf(u) = int_D |grad u|^-2 dx over concave u: D -> [0, 1], D the unit disk
(Lokutsievskiy-Wachsmuth-Zelikin, Calc. Var. 2022, arXiv:2009.12128, with u -> -u).

Theorem (LOWER-BOUND.md). If U(a) >= the largest perimeter of a convex subset of D with area a,
for every a in [0, pi], and U is continuous with U >= 4, then for every admissible u

    J_inf(u) >= S(U)^3,   S(U) = int_0^pi U(a)^(-2/3) da.

This file evaluates S for two choices of U:
  * elementary: U(a) = min(4 + 2a, 2 pi) (proved in LOWER-BOUND.md, Lemma 2);
  * exact:      U(a) = Pmax(a), the maximal perimeter, characterised by Bogosel
                (arXiv:2402.05648, Theorem 6): an inscribed m-gon with central angles
                theta_1 <= theta_2 = ... = theta_m.
Every reported lower bound is computed with mpmath interval arithmetic and exact rational
accumulation, then rounded down.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

import mpmath

iv = mpmath.iv
IV_DPS = 30


# ---------------------------------------------------------------------------
# exact endpoints of mpmath intervals (never use mpmath's interval ordering: undecided comparisons
# return None in mpmath 1.3.0 and raise in 1.4.x)
# ---------------------------------------------------------------------------
def _raw_to_fraction(raw) -> Fraction:
    sign, man, exp, bc = raw
    man = int(man)
    if man == 0:
        if exp == 0 and bc == 0:
            return Fraction(0)
        raise ValueError("infinite or undefined interval endpoint")
    v = Fraction(man) * (Fraction(2) ** int(exp))
    return -v if sign else v


def lo_frac(x) -> Fraction:
    return _raw_to_fraction(x._mpi_[0])


def hi_frac(x) -> Fraction:
    return _raw_to_fraction(x._mpi_[1])


def _ivfrac(q: Fraction):
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def round_down(q: Fraction, digits: int) -> str:
    n = math.floor(q * 10 ** digits)
    st = str(abs(n)).rjust(digits + 1, "0")
    return ("-" if n < 0 else "") + st[:-digits] + "." + st[-digits:]


def round_up(q: Fraction, digits: int) -> str:
    n = math.ceil(q * 10 ** digits)
    st = str(abs(n)).rjust(digits + 1, "0")
    return ("-" if n < 0 else "") + st[:-digits] + "." + st[-digits:]


def _pow_m23(P):
    """Interval enclosure of P^(-2/3) for an interval P > 0."""
    return iv.exp(-(iv.mpf(2) / 3) * iv.log(P))


# ---------------------------------------------------------------------------
# elementary bound: U(a) = min(4 + 2a, 2 pi), crossover at a = pi - 2
# S = 1.5 ((2 pi)^(1/3) - 4^(1/3)) + 2 (2 pi)^(-2/3)
# ---------------------------------------------------------------------------
def elementary():
    old = iv.dps
    iv.dps = IV_DPS
    try:
        two_pi = 2 * iv.pi
        third = iv.mpf(1) / 3
        S = iv.mpf(3) / 2 * (iv.exp(third * iv.log(two_pi)) - iv.exp(third * iv.log(iv.mpf(4)))) \
            + 2 * _pow_m23(two_pi)
        B = S * S * S
        return {"S_lo": lo_frac(S), "S_hi": hi_frac(S), "bound_lo": lo_frac(B), "bound_hi": hi_frac(B)}
    finally:
        iv.dps = old


def elementary_float() -> float:
    return (1.5 * ((2 * math.pi) ** (1 / 3) - 4 ** (1 / 3)) + 2 * (2 * math.pi) ** (-2 / 3)) ** 3


def Q(a: float) -> float:
    """Elementary perimeter bound of Lemma 2."""
    return min(4 + 2 * a, 2 * math.pi)


# ---------------------------------------------------------------------------
# Bogosel's family: for m >= 3 and t = theta_1 in [0, 2 pi/m], theta_2 = (2 pi - t)/(m - 1),
# area a = (sin t + (m-1) sin theta_2)/2 and perimeter P = 2 sin(t/2) + 2 (m-1) sin(theta_2/2).
# t = 0 gives the regular (m-1)-gon (the segment for m = 3), t = 2 pi/m the regular m-gon.
# On each family a and P increase with t (LOWER-BOUND.md, Lemma 3).
# ---------------------------------------------------------------------------
def family_float(m: int, t: float):
    th2 = (2 * math.pi - t) / (m - 1)
    return (0.5 * (math.sin(t) + (m - 1) * math.sin(th2)),
            2 * math.sin(t / 2) + 2 * (m - 1) * math.sin(th2 / 2))


def family_iv(m: int, t):
    th2 = (2 * iv.pi - t) / (m - 1)
    a = (iv.sin(t) + (m - 1) * iv.sin(th2)) / 2
    P = 2 * iv.sin(t / 2) + 2 * (m - 1) * iv.sin(th2 / 2)
    return a, P


def regular_area(m: int) -> float:
    return 0.5 * m * math.sin(2 * math.pi / m)


def pmax(a: float) -> float:
    """Float value of Bogosel's maximal perimeter for area a (tests and plots only)."""
    if a <= 0:
        return 4.0
    if a >= math.pi - 1e-9:   # (an over-estimate in this last sliver; avoids a huge m loop)
        return 2 * math.pi
    m = 3
    while regular_area(m) < a:
        m += 1
    lo, hi = 0.0, 2 * math.pi / m
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if family_float(m, mid)[0] < a:
            lo = mid
        else:
            hi = mid
    return family_float(m, hi)[1]


def band_perimeter(a: float) -> float:
    """Perimeter of the centred band of the unit disk with area a (a feasible convex set)."""
    lo, hi = 0.0, math.pi / 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.sin(2 * mid) + 2 * mid < a:
            lo = mid
        else:
            hi = mid
    return 4 * math.cos(hi) + 4 * hi


def cells_for(m: int, n3: int, n_mid: int, n_far: int, m_mid: int) -> int:
    if m == 3:
        return n3
    return n_mid if m <= m_mid else n_far


def bogosel_bound(M: int = 400, n3: int = 20000, n_mid: int = 2000, n_far: int = 200,
                  m_mid: int = 60, progress=None):
    """Rigorous lower and upper Riemann sums of S = int_0^pi Pmax(a)^(-2/3) da.

    Lower sum: on each cell, (lower bound of the cell's a-length) * (lower bound of P^(-2/3) at the
    cell's right end), because P increases along the cell. Upper sum: the mirror image.
    Areas above the regular M-gon use Pmax <= 2 pi (lower) and Pmax >= P(regular M-gon) (upper)."""
    old = iv.dps
    iv.dps = IV_DPS
    try:
        S_lo = Fraction(0)
        S_hi = Fraction(0)
        n_cells = 0
        neg_da = 0
        for m in range(3, M + 1):
            n = cells_for(m, n3, n_mid, n_far, m_mid)
            step = (2 * iv.pi / m) / n
            a0, P0 = family_iv(m, iv.mpf(0))
            for k in range(1, n + 1):
                t1 = step * k
                a1, P1 = family_iv(m, t1)
                da_lo = lo_frac(a1) - hi_frac(a0)
                da_hi = hi_frac(a1) - lo_frac(a0)
                if da_lo < 0:
                    neg_da += 1
                    da_lo = Fraction(0)
                S_lo += da_lo * lo_frac(_pow_m23(P1))
                S_hi += da_hi * hi_frac(_pow_m23(P0))
                a0, P0 = a1, P1
                n_cells += 1
            if progress and (m <= 5 or m % 50 == 0):
                progress(m, float(S_lo), float(S_hi))
        # tail: areas between the regular M-gon (= a0, P0 now) and pi
        pi_iv = iv.pi
        tail_lo = lo_frac(pi_iv) - hi_frac(a0)
        tail_hi = hi_frac(pi_iv) - lo_frac(a0)
        S_lo += max(tail_lo, Fraction(0)) * lo_frac(_pow_m23(2 * iv.pi))
        S_hi += tail_hi * hi_frac(_pow_m23(P0))
        S_lo_iv = _ivfrac(S_lo)
        S_hi_iv = _ivfrac(S_hi)
        B_lo = lo_frac(S_lo_iv * S_lo_iv * S_lo_iv)
        B_hi = hi_frac(S_hi_iv * S_hi_iv * S_hi_iv)
        return {"S_lo": S_lo, "S_hi": S_hi, "bound_lo": B_lo, "bound_hi": B_hi,
                "n_cells": n_cells, "cells_with_negative_da_clamped": neg_da,
                "grid": {"M": M, "n3": n3, "n_mid": n_mid, "n_far": n_far, "m_mid": m_mid},
                "tail_area": float(tail_hi)}
    finally:
        iv.dps = old


def generic_lower_sum(P_of_a, n: int) -> float:
    """Float lower Riemann sum of int_0^pi P(a)^(-2/3) da for increasing P, cubed (tests)."""
    h = math.pi / n
    s = 0.0
    for k in range(1, n + 1):
        s += h * P_of_a(k * h) ** (-2 / 3)
    return s ** 3


# ---------------------------------------------------------------------------
# random convex polygons (consistency checks of the perimeter bounds)
# ---------------------------------------------------------------------------
def convex_hull(pts):
    pts = sorted(set(pts))
    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def area_perimeter(poly):
    n = len(poly)
    A = 0.0
    P = 0.0
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        A += x0 * y1 - x1 * y0
        P += math.hypot(x1 - x0, y1 - y0)
    return abs(A) / 2, P


def random_checks(n_trials: int = 20000, seed: int = 20261129):
    """Largest P - Pmax(A) and P - Q(A) over random convex polygons in the disk (should be <= 0)."""
    rng = random.Random(seed)
    worst_bog = -1e9
    worst_q = -1e9
    for i in range(n_trials):
        kind = i % 3
        if kind == 0:   # inscribed polygon, random central angles
            k = rng.randint(2, 12)
            ang = sorted(rng.uniform(0, 2 * math.pi) for _ in range(k))
            pts = [(math.cos(t), math.sin(t)) for t in ang]
        elif kind == 1:  # hull of random points in the disk
            k = rng.randint(3, 40)
            pts = []
            while len(pts) < k:
                x, y = rng.uniform(-1, 1), rng.uniform(-1, 1)
                if x * x + y * y <= 1:
                    pts.append((x, y))
        else:            # thin shapes near a long chord
            t0 = rng.uniform(0, 2 * math.pi)
            w = rng.uniform(0, 0.3)
            pts = [(math.cos(t0), math.sin(t0)), (math.cos(t0 + math.pi - w), math.sin(t0 + math.pi - w))]
            for _ in range(rng.randint(1, 4)):
                t = rng.uniform(0, 2 * math.pi)
                r = rng.uniform(0.9, 1.0)
                pts.append((r * math.cos(t), r * math.sin(t)))
        hull = convex_hull(pts)
        if len(hull) < 3:
            continue
        A, P = area_perimeter(hull)
        worst_bog = max(worst_bog, P - pmax(A))
        worst_q = max(worst_q, P - Q(A))
    return {"trials": n_trials, "seed": seed, "max_P_minus_Pmax": worst_bog, "max_P_minus_Q": worst_q}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--quick", action="store_true", help="coarse grid (smoke test)")
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    t0 = time.time()

    el = elementary()
    print("ELEM S_lo=%s bound_lo=%s bound_hi=%s float=%.12f" % (
        round_down(el["S_lo"], 12), round_down(el["bound_lo"], 12), round_up(el["bound_hi"], 12),
        elementary_float()), flush=True)

    def prog(m, lo, hi):
        print("PROGRESS m=%d S_lo=%.12f S_hi=%.12f t=%.0fs" % (m, lo, hi, time.time() - t0), flush=True)

    if args.quick:
        bg = bogosel_bound(M=40, n3=400, n_mid=40, n_far=10, m_mid=10, progress=prog)
    else:
        bg = bogosel_bound(progress=prog)
    print("BOGOSEL S_lo=%s S_hi=%s bound_lo=%s bound_hi=%s cells=%d clamped=%d" % (
        round_down(bg["S_lo"], 12), round_up(bg["S_hi"], 12), round_down(bg["bound_lo"], 12),
        round_up(bg["bound_hi"], 12), bg["n_cells"], bg["cells_with_negative_da_clamped"]), flush=True)

    rc = random_checks(2000 if args.quick else 20000)
    print("RANDOM max(P-Pmax)=%.3e max(P-Q)=%.3e trials=%d" % (
        rc["max_P_minus_Pmax"], rc["max_P_minus_Q"], rc["trials"]), flush=True)

    curve = []
    for i in range(1, 64):
        a = math.pi * i / 64
        curve.append({"a": round(a, 6), "Pmax": round(pmax(a), 9), "band": round(band_perimeter(a), 9),
                      "Q": round(Q(a), 9)})

    radial = generic_lower_sum(lambda a: 2 * math.sqrt(math.pi * a), 200000)
    res = {
        "what": "Lower bounds on min J_inf (Newton's problem at infinite height); LOWER-BOUND.md",
        "mpmath_version": mpmath.__version__,
        "python": sys.version.split()[0],
        "iv_dps": IV_DPS,
        "quick": bool(args.quick),
        "trivial_pi_over_4": math.pi / 4,
        "elementary": {"S_lo": round_down(el["S_lo"], 15), "bound_lo": round_down(el["bound_lo"], 15),
                       "bound_hi": round_up(el["bound_hi"], 15), "bound_float": elementary_float()},
        "bogosel": {"S_lo": round_down(bg["S_lo"], 15), "S_hi": round_up(bg["S_hi"], 15),
                    "bound_lo": round_down(bg["bound_lo"], 15), "bound_hi": round_up(bg["bound_hi"], 15),
                    "n_cells": bg["n_cells"],
                    "cells_with_negative_da_clamped": bg["cells_with_negative_da_clamped"],
                    "grid": bg["grid"], "tail_area": bg["tail_area"]},
        "radial_check": {"lower_sum_cubed": radial, "exact_27pi_over_32": 27 * math.pi / 32},
        "random_checks": rc,
        "perimeter_curve": curve,
        "upper_bound_best_body": 2.139803452352976,
        "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(args.out_dir, "lower_bound_results.json"), "w") as f:
        json.dump(res, f, indent=1)
    ok = (bg["bound_lo"] > el["bound_lo"] > Fraction(math.pi / 4)
          and rc["max_P_minus_Pmax"] <= 1e-9 and rc["max_P_minus_Q"] <= 1e-9)
    print("SUMMARY elementary_bound>=%s bogosel_bound>=%s bogosel_bound<=%s consistency=%s" % (
        round_down(el["bound_lo"], 6), round_down(bg["bound_lo"], 6), round_up(bg["bound_hi"], 6),
        "ok" if ok else "FAILED"), flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
