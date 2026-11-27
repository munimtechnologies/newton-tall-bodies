# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Arm 4 "straddle": improve the Lokutsievskiy-Zelikin body where a conical part meets
its flat face (pre-registered in PREREG-STRADDLE.md before any output existed).

Problem: Newton's problem at infinite height (Lokutsievskiy, Wachsmuth & Zelikin,
Calc. Var. 61 (2022), arXiv:2009.12128), concave convention

    J_inf(u) = int_{unit disk} |grad u|^-2 dx,   u concave, 0 <= u <= 1.

Local structure of the LZ body at the rim point N = (0, 1) (D_2 symmetry):
  * P0 = (a, 0, 1) and P0' = (-a, 0, 1) are the ends of the top ridge;
  * the cone C+ with apex P0 covers the rim arc [pi/2 - eps, pi/2], its mirror C- with
    apex P0' covers [pi/2, pi/2 + eps] (eps = 0.296085);
  * between them lies the flat triangle F = (P0, P0', N) on the plane z = 1 - y, which
    is the common tangent plane of C+ and C- along their generators to N.

Arm 3 (conefix.py) only modifies the cones and must stop at pi/2. The straddle adds one
point on the symmetry axis,

    P = (0, y, h),  h = (1 - y cos d) / (1 - a sin d),  a tan d < y < 1,  0 < d <= D_MAX,

the point where the tangent planes T+ of C+ at rim angle pi/2 - d and T- of C- at
pi/2 + d meet above (0, y). The surface of conv(body U {P}) over the region
(sector of C+ over [pi/2-d, pi/2]) U F U (sector of C- over [pi/2, pi/2+d]) is
  * the triangle (P0, b(pi/2-d), P) on T+ and its mirror (P0', P, b(pi/2+d)) on T-,
  * the cone from P over the rim arc [pi/2 - d, pi/2 + d],
  * the triangle Pi = (P0, P, P0') on the plane z = 1 - (1 - h) Y / y,
and is unchanged elsewhere (proof in PREREG-STRADDLE.md). So, exactly,

  dJ_s = 2 A1 (1 - a sin d)^2 + C(P; pi/2-d, pi/2+d) + a y^3 / (1-h)^2
         - 2 C(P0; pi/2-d, pi/2) - a,

with 2 A1 = y sin d + a (1-y) - a (1 - cos d) and C(p, h; ta, tb) = 1/(2h^2) int (1-p.b)^3.
The LZ body has two such junctions (at N and at -N), so J = J_LZ + 2 dJ_s, and with
tangent-plane chains of arm 3 on [t_0, t_n], t_n <= pi/2 - d, on all four conical parts,
J = J_LZ + 4 dJ_chain + 2 dJ_s.

Hand expansion (PREREG-STRADDLE.md, delta = 1 - y fixed, d -> 0):
  dJ_s = c2 d^2 + c3 d^3 + O(d^4),
  c2 = a delta (3 a^2 / y - 1),
  c3 = 2 a^2 y + 4 a^2 delta - 2 y / 3 + 2 a^4 delta + 6 a^4 delta^2 / y + 4 a^4 delta^3 / y^2.
Since 3 a^2 = 0.843 < 1, c2 < 0 for 3 a^2 < y < 1: a gain of SECOND order in the size of
the modification, where LWZ's Theorem 6 construction inside a cone gains at third order.
"""
from __future__ import annotations

import math

import numpy as np

import conefix as cf

A_LZ = cf.A_LZ
EPS_LZ = cf.EPS_LZ
D_MAX = 0.25            # below eps_LZ = 0.296085, and pi/2 - D_MAX > T_LO = 1.30 for chains
D_MIN = 1e-4
Y_MIN = 0.2             # keeps T_t(P) decreasing on [pi/2 - d, pi/2] (proof, PREREG-STRADDLE.md)
GL_X, GL_W = np.polynomial.legendre.leggauss(24)


# ---------------------------------------------------------------------------
# hand expansion (to be tested by the job, criterion S1)
# ---------------------------------------------------------------------------
def c2_coef(y, a=A_LZ):
    return a * (1 - y) * (3 * a * a / y - 1)


def c3_coef(y, a=A_LZ):
    dl = 1 - y
    a2, a4 = a * a, a ** 4
    return (2 * a2 * y + 4 * a2 * dl - 2 * y / 3 + 2 * a4 * dl + 6 * a4 * dl * dl / y
            + 4 * a4 * dl ** 3 / (y * y))


# ---------------------------------------------------------------------------
# float evaluator (optimisation), vectorised, cancellation-free
# ---------------------------------------------------------------------------
def straddle_float(d, delta, a=A_LZ):
    """dJ_s for half-width d and delta = 1 - y (numpy arrays broadcast)."""
    d, delta = np.broadcast_arrays(np.asarray(d, dtype=float), np.asarray(delta, dtype=float))
    y = 1.0 - delta
    s2 = np.sin(0.5 * d) ** 2
    sd = np.sin(d)
    Dn = 1.0 - a * sd
    num = delta + 2.0 * y * s2                   # = 1 - y cos d, no cancellation
    h = num / Dn
    omh = (Dn - num) / Dn                        # 1 - h
    tri = (y * sd + a * delta - 2.0 * a * s2) * Dn * Dn
    sig = d[..., None] * GL_X
    f = delta[..., None] + 2.0 * y[..., None] * np.sin(0.5 * sig) ** 2   # 1 - y cos(sigma)
    cone_new = d * np.sum(GL_W * f ** 3, axis=-1) / (2.0 * h * h)
    pi_t = a * y ** 3 / (omh * omh)
    old = 2.0 * cf.cone_value(a, 0.0, 1.0, np.pi / 2 - d, np.pi / 2, M=np) + a
    out = tri + cone_new + pi_t - old
    return out if out.ndim else float(out)


def straddle_point(d, delta, a=A_LZ):
    y = 1.0 - delta
    h = (delta + 2.0 * y * math.sin(0.5 * d) ** 2) / (1.0 - a * math.sin(d))
    return (0.0, y, h)


# ---------------------------------------------------------------------------
# generic evaluator (math / mpmath / mpmath.iv), closed form
# ---------------------------------------------------------------------------
def straddle_generic(d, delta, a, M):
    """All pieces of the straddle in backend M. d, delta, a already of the backend type."""
    y = 1 - delta
    s2 = M.sin(d / 2) ** 2
    sd = M.sin(d)
    Dn = 1 - a * sd
    num = delta + 2 * y * s2
    h = num / Dn
    omh = (Dn - num) / Dn
    tri_area = y * sd + a * delta - 2 * a * s2          # both triangles together
    w = Dn * Dn
    half_pi = M.pi / 2
    zero, one = a * 0, a * 0 + 1
    cone_new = cf.cone_value(zero, y, h, half_pi - d, half_pi + d, M)
    pi_area = a * y
    pi_term = a * y * y * y / (omh * omh)
    old_cones = 2 * cf.cone_value(a, zero, one, half_pi - d, half_pi, M)
    dJ = tri_area * w + cone_new + pi_term - old_cones - a
    cone_area_new = cf.cone_area(zero, y, half_pi - d, half_pi + d, M)
    old_area = 2 * cf.cone_area(a, zero, half_pi - d, half_pi, M) + a
    return {"dJ": dJ, "h": h, "one_minus_h": omh, "y": y, "tri_area": tri_area,
            "cone_area_new": cone_area_new, "pi_area": pi_area,
            "tiling_error": tri_area + cone_area_new + pi_area - old_area,
            "h_minus_delta": h - delta}


def mp_value(d, delta, a=A_LZ, dps=50):
    """50-digit dJ_s for exact binary inputs d, delta."""
    import mpmath
    mpmath.mp.dps = dps
    r = straddle_generic(mpmath.mpf(float(d)), mpmath.mpf(float(delta)), mpmath.mpf(repr(a)), mpmath)
    return r["dJ"]


def validity_float(d, delta, a=A_LZ) -> dict:
    r = straddle_generic(float(d), float(delta), float(a), math)
    y = 1.0 - float(delta)
    checks = {
        "d_in_range": 0.0 < float(d) <= D_MAX,
        "delta_positive": float(delta) > 0.0,
        "y_above_a_tan_d": y > a * math.tan(float(d)),
        "y_ge_0.2": y >= Y_MIN,
        "h_below_1": r["one_minus_h"] > 0.0,
        "h_above_flat_face": r["h_minus_delta"] > 0.0,
        "triangles_ccw": r["tri_area"] > 0.0,
        "cone_area_positive": r["cone_area_new"] > 0.0,
        "tiling_error": float(r["tiling_error"]),
    }
    checks["ok"] = all(v for k, v in checks.items() if k != "tiling_error") and abs(checks["tiling_error"]) < 1e-13
    return checks


def interval_straddle(d, delta, a_lo=A_LZ - 1e-12, a_hi=A_LZ + 1e-12, dps=60) -> dict:
    """Rigorous enclosure of dJ_s over all apex abscissae a in [a_lo, a_hi] (mpmath.iv),
    with rigorous validity checks. d and delta are exact binary floats. P depends on a
    through h; the enclosure covers the body built from the true a."""
    import mpmath
    from mpmath import iv
    old = iv.dps
    iv.dps = dps
    try:
        dd, dl = iv.mpf(float(d)), iv.mpf(float(delta))
        av = iv.mpf([float(a_lo), float(a_hi)])
        r = straddle_generic(dd, dl, av, iv)

        def lo(x):
            return mpmath.mp.make_mpf(x._mpi_[0])

        def hi(x):
            return mpmath.mp.make_mpf(x._mpi_[1])

        checks = {
            "d_positive": float(d) > 0.0,
            "d_le_D_MAX": float(d) <= D_MAX,
            "delta_positive": float(delta) > 0.0,
            "y_ge_0.2": lo(r["y"]) >= Y_MIN,
            "h_below_1": lo(r["one_minus_h"]) > 0,
            "h_above_flat_face": lo(r["h_minus_delta"]) > 0,
            "triangles_ccw": lo(r["tri_area"]) > 0,
            "cone_area_positive": lo(r["cone_area_new"]) > 0,
        }
        checks["ok"] = all(checks.values())
        return {"dJ_lower": mpmath.nstr(lo(r["dJ"]), 25), "dJ_upper": mpmath.nstr(hi(r["dJ"]), 25),
                "dJ_upper_is_negative": bool(hi(r["dJ"]) < 0),
                "dJ_width": mpmath.nstr(hi(r["dJ"]) - lo(r["dJ"]), 5),
                "a_interval": [a_lo, a_hi], "dps": dps, "checks": checks}
    finally:
        iv.dps = old


def chain_end_ok(t_last, d) -> bool:
    """Rigorous check t_n <= pi/2 - d (chain stays on the cone side of the straddle)."""
    import mpmath
    from mpmath import iv
    old = iv.dps
    iv.dps = 60
    try:
        x = iv.pi / 2 - iv.mpf(float(d)) - iv.mpf(float(t_last))
        return bool(mpmath.mp.make_mpf(x._mpi_[0]) >= 0)
    finally:
        iv.dps = old


# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------
def tangent_plane_height(t, x, y, apex_x, a=A_LZ):
    """Height at (x, y) of the tangent plane of the cone with apex (apex_x, 0, 1) along
    its generator to b(t): z = (1 - b.x) / (1 - apex_x cos t)."""
    return (1 - math.cos(t) * x - math.sin(t) * y) / (1 - apex_x * math.cos(t))


def body_points(d, delta, chain_points=(), a=A_LZ):
    """All points (concave convention) added to the LZ body: 4 copies of each chain point
    and the two straddle points (0, +-y, h)."""
    pts = cf.all_symmetric_copies(list(chain_points)) if chain_points else []
    _, y, h = straddle_point(d, delta, a)
    return pts + [(0.0, y, h), (0.0, -y, h)]


def test_body_base_value(a=A_LZ) -> float:
    """Exact J_inf of conv(disk U {(+-a, 0, 1)}): two cones over half circles and two flat
    triangles of area a with |grad u| = 1. Its structure near (0, +-1) is that of the LZ body."""
    return 2 * cf.cone_value(a, 0.0, 1.0, -math.pi / 2, math.pi / 2, M=math) + 2 * a
