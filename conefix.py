# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Exact drag change from replacing a conical part by a tangent-plane chain (arm 3).

Problem: Newton's problem at infinite height (Lokutsievskiy, Wachsmuth & Zelikin,
Calc. Var. 61 (2022), arXiv:2009.12128), concave convention

    J_inf(u) = int_{unit disk} |grad u|^-2 dx,   u concave, 0 <= u <= 1.

The best published body is the Lokutsievskiy-Zelikin (LZ) body, J_inf = 2.140225047120.
It has four congruent conical parts (D_2 symmetry). One of them is the cone with apex
P0 = (a, 0, 1), a = v'(+0) = 0.5300674211893, over the rim arc [pi/2 - 0.296085, pi/2].
LWZ (Theorem 6) proved that this part can be improved, but gave no improved body.

Construction (all angles inside the conical arc, t_0 < t_1 < ... < t_n):
  * T_t is the cone's tangent plane along the generator to b(t) = (cos t, sin t). It
    contains P0 and the rim tangent line at b(t), so it supports the whole body.
  * X_i = b(m_i) / cos(d_i) is where the rim tangent lines at t_{i-1} and t_i meet
    (m_i, d_i: mid-angle and half-width of [t_{i-1}, t_i]).
  * P_i = P0 + s_i (X_i - P0), height 1 - s_i, with 0 < s_i < smax_i (|p_i| < 1).
    P_i lies on T_{t_{i-1}} and on T_{t_i}, and strictly above the cone.
Then conv(body U {P_1..P_n}) differs from the body only over the sector between the
generators to b(t_0) and b(t_n), where its surface consists of
  * faces on T_{t_i}: the triangles (P0, b_{i-1}, P_i) and (P0, P_i, b_i),
  * cones from P_i over the arcs [t_{i-1}, t_i].
Every face plane supports the new body, and the pieces tile the sector (proof in
PREREG-CONEFIX.md), so the drag change is exact:

  dJ = sum_i [ A(P0,b_{i-1},p_i) w(t_{i-1}) + A(P0,p_i,b_i) w(t_i) + C(p_i,h_i,t_{i-1},t_i) ]
       - C(p0, 1, t_0, t_n),

with w(t) = (1 - p0.b(t))^2 (= |grad T_t|^-2) and C(p, h, ta, tb) = 1/(2 h^2) int (1 - p.b)^3 dt,
a cubic trigonometric polynomial with a closed-form antiderivative. Applying the same chain
to all four conical parts gives J_inf(new body) = J_LZ + 4 dJ.

Three evaluators are provided: a vectorised float one for optimisation, a generic loop
one that runs in floats, mpmath (any precision) or mpmath interval arithmetic (rigorous
enclosure), and a validity checker.
"""
from __future__ import annotations

import math

import numpy as np

A_LZ = 0.5300674211893          # v'(+0), LWZ 2022 Sec. 6 / LZ 2020
EPS_LZ = 0.296085               # angular width of the LZ conical part
J_LZ = 2.140225047120           # J_inf of the LZ body
ALPHA_LZ = math.pi / 2 - EPS_LZ  # start of the conical arc (~1.274711)
T_LO = 1.30                     # chains stay in [T_LO, pi/2], a 0.025 rad margin
T_HI = math.pi / 2


# ---------------------------------------------------------------------------
# closed forms
# ---------------------------------------------------------------------------
def cone_G(c1, c2, t, M=np):
    """Antiderivative of (1 - c1 cos t - c2 sin t)^3 in t."""
    s, c = M.sin(t), M.cos(t)
    iA = c1 * s - c2 * c
    iA2 = c1 * c1 * (t / 2 + s * c / 2) + c1 * c2 * s * s + c2 * c2 * (t / 2 - s * c / 2)
    iA3 = (c1 ** 3 * (s - s ** 3 / 3) - c1 * c1 * c2 * c ** 3 + c1 * c2 * c2 * s ** 3
           + c2 ** 3 * (-c + c ** 3 / 3))
    return t - 3 * iA + 3 * iA2 - iA3


def cone_value(px, py, h, ta, tb, M=np):
    """J_inf contribution of the cone with apex (px, py, h) over the rim arc [ta, tb]."""
    return (cone_G(px, py, tb, M) - cone_G(px, py, ta, M)) / (2 * h * h)


def cone_area(px, py, ta, tb, M=np):
    """Projected area of the cone region with apex (px, py) over the arc [ta, tb]."""
    return ((tb - ta) - px * (M.sin(tb) - M.sin(ta)) + py * (M.cos(tb) - M.cos(ta))) / 2


def tri(ax, ay, bx, by, cx, cy):
    """Signed area of the triangle (a, b, c), positive if counter-clockwise."""
    return ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)) / 2


def smax_of(p0x, p0y, vx, vy, M=np):
    """Largest s with |p0 + s v| <= 1."""
    vv = vx * vx + vy * vy
    pv = p0x * vx + p0y * vy
    pp = p0x * p0x + p0y * p0y
    return (-pv + M.sqrt(pv * pv - vv * (pp - 1))) / vv


# ---------------------------------------------------------------------------
# vectorised float evaluator (optimisation)
# ---------------------------------------------------------------------------
def delta_vec(t, frac, a=A_LZ):
    """dJ for angles t (n+1,) and fractions frac = s / smax (n,). Float, numpy."""
    t = np.asarray(t, dtype=float)
    frac = np.asarray(frac, dtype=float)
    m = 0.5 * (t[:-1] + t[1:])
    d = 0.5 * (t[1:] - t[:-1])
    cd = np.cos(d)
    xx, xy = np.cos(m) / cd, np.sin(m) / cd
    vx, vy = xx - a, xy
    s = smax_of(a, 0.0, vx, vy) * frac
    px, py, h = a + s * vx, s * vy, 1.0 - s
    bx, by = np.cos(t), np.sin(t)
    w = (1.0 - a * bx) ** 2
    A1 = tri(a, 0.0, bx[:-1], by[:-1], px, py)
    A2 = tri(a, 0.0, px, py, bx[1:], by[1:])
    cones = cone_value(px, py, h, t[:-1], t[1:])
    return float(np.sum(A1 * w[:-1] + A2 * w[1:] + cones) - cone_value(a, 0.0, 1.0, t[0], t[-1]))


def abs_s(t, frac, a=A_LZ):
    t = np.asarray(t, dtype=float)
    m = 0.5 * (t[:-1] + t[1:])
    d = 0.5 * (t[1:] - t[:-1])
    xx, xy = np.cos(m) / np.cos(d), np.sin(m) / np.cos(d)
    return smax_of(a, 0.0, xx - a, xy) * np.asarray(frac, dtype=float)


# ---------------------------------------------------------------------------
# generic evaluator (float / mpmath / mpmath.iv), absolute s, general apex p0
# ---------------------------------------------------------------------------
def chain_generic(t, s, p0=(A_LZ, 0.0), M=math, conv=float):
    """Return dict with dJ, the points, all piece areas and smax, in backend M.

    t: n+1 angles, s: n absolute parameters, p0: apex (height 1). conv converts the
    float inputs to the backend's number type (exactly, for mpmath backends).
    """
    t = [conv(x) for x in t]
    s = [conv(x) for x in s]
    p0x, p0y = conv(p0[0]), conv(p0[1])
    n = len(s)
    assert len(t) == n + 1
    b = [(M.cos(x), M.sin(x)) for x in t]
    w = [(1 - p0x * bx - p0y * by) ** 2 for bx, by in b]
    total = 0
    pts, smax, tris, cone_areas = [], [], [], []
    for i in range(1, n + 1):
        mi = (t[i - 1] + t[i]) / 2
        di = (t[i] - t[i - 1]) / 2
        cd = M.cos(di)
        xx, xy = M.cos(mi) / cd, M.sin(mi) / cd
        vx, vy = xx - p0x, xy - p0y
        smax.append(smax_of(p0x, p0y, vx, vy, M))
        si = s[i - 1]
        px, py, h = p0x + si * vx, p0y + si * vy, 1 - si
        A1 = tri(p0x, p0y, b[i - 1][0], b[i - 1][1], px, py)
        A2 = tri(p0x, p0y, px, py, b[i][0], b[i][1])
        total = total + A1 * w[i - 1] + A2 * w[i] + cone_value(px, py, h, t[i - 1], t[i], M)
        pts.append((px, py, h))
        tris += [A1, A2]
        cone_areas.append(cone_area(px, py, t[i - 1], t[i], M))
    total = total - cone_value(p0x, p0y, 1, t[0], t[n], M)
    return {"dJ": total, "points": pts, "smax": smax, "tri_areas": tris,
            "cone_areas": cone_areas,
            "sector_area": cone_area(p0x, p0y, t[0], t[n], M)}


def validity_float(t, s, p0=(A_LZ, 0.0), t_lo=T_LO, t_hi=T_HI) -> dict:
    """Float check of every hypothesis of the construction."""
    r = chain_generic(t, s, p0)
    t = list(map(float, t))
    checks = {
        "angles_increasing": all(t[i] < t[i + 1] for i in range(len(t) - 1)),
        "inside_conical_arc": t[0] >= t_lo and t[-1] <= t_hi,
        "s_positive": all(x > 0 for x in s),
        "s_below_smax": all(si < sm for si, sm in zip(s, r["smax"])),
        "triangles_ccw": all(A > 0 for A in r["tri_areas"]),
        "cone_areas_positive": all(A > 0 for A in r["cone_areas"]),
        "points_inside_disk": all(math.hypot(px, py) < 1 for px, py, _ in r["points"]),
        "tiling_error": float(sum(r["tri_areas"]) + sum(r["cone_areas"]) - r["sector_area"]),
    }
    checks["ok"] = all(v for k, v in checks.items() if k != "tiling_error") and abs(checks["tiling_error"]) < 1e-12
    return checks


# ---------------------------------------------------------------------------
# rigorous enclosure with mpmath interval arithmetic
# ---------------------------------------------------------------------------
def interval_enclosure(t, s, a_lo=A_LZ - 1e-12, a_hi=A_LZ + 1e-12, dps=40) -> dict:
    """Interval enclosure of dJ and rigorous validity checks.

    The apex abscissa a = v'(+0) is only known numerically, so it enters as the interval
    [a_lo, a_hi]; the points P_i are defined relative to the true apex. t and s are the
    exact binary floats given.
    """
    import mpmath
    from mpmath import iv

    old_dps, old_prec = iv.dps, mpmath.mp.prec
    iv.dps = dps
    try:
        a = iv.mpf([float(a_lo), float(a_hi)])

        def conv(x):
            return iv.mpf(float(x))   # exact: binary floats are representable

        tt = [conv(x) for x in t]
        ss = [conv(x) for x in s]
        # the apex is an interval, so the points P_i follow the true LZ vertex
        r = chain_generic(tt, ss, p0=(a, iv.mpf(0)), M=iv, conv=lambda x: x)

        def bounds(x):
            # exact endpoints of an interval (no rounding)
            return mpmath.mp.make_mpf(x._mpi_[0]), mpmath.mp.make_mpf(x._mpi_[1])

        mpmath.mp.prec = iv.prec + 64
        lo, hi = bounds(r["dJ"])

        def pos(x):
            return bounds(x)[0] > 0

        half_pi = iv.pi / 2
        checks = {
            "angles_increasing": all(float(t[i]) < float(t[i + 1]) for i in range(len(t) - 1)),
            "t0_ge_T_LO": float(t[0]) >= T_LO,
            "tn_le_pi_over_2": bounds(half_pi - tt[-1])[0] >= 0,
            "s_positive": all(float(x) > 0 for x in s),
            "s_below_smax": all(pos(sm - si) for si, sm in zip(ss, r["smax"])),
            "triangles_ccw": all(pos(A) for A in r["tri_areas"]),
            "cone_areas_positive": all(pos(A) for A in r["cone_areas"]),
        }
        checks["ok"] = all(checks.values())
        return {"dJ_upper_is_negative": bool(hi < 0),
                "dJ_lower": mpmath.nstr(lo, 25), "dJ_upper": mpmath.nstr(hi, 25),
                "dJ_width": mpmath.nstr(hi - lo, 5), "four_dJ_upper": mpmath.nstr(4 * hi, 25),
                "a_interval": [a_lo, a_hi], "dps": dps, "checks": checks}
    finally:
        iv.dps = old_dps
        mpmath.mp.prec = old_prec


def mp_value(t, s, a=A_LZ, dps=50) -> str:
    import mpmath
    mpmath.mp.dps = dps
    r = chain_generic(t, s, p0=(mpmath.mpf(repr(a)), mpmath.mpf(0)), M=mpmath,
                      conv=lambda x: x if isinstance(x, mpmath.mpf) else mpmath.mpf(float(x)))
    return mpmath.nstr(r["dJ"], 30)


# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------
def chain_points(t, s, a=A_LZ):
    """Float points (x, y, height) of the chain on the cone with apex (a, 0, 1)."""
    return [tuple(map(float, p)) for p in chain_generic(t, s, p0=(a, 0.0))["points"]]


def all_symmetric_copies(points):
    """The four D_2 images (x, y), (x, -y), (-x, y), (-x, -y) of each chain point."""
    out = []
    for x, y, h in points:
        for sx in (1, -1):
            for sy in (1, -1):
                out.append((sx * x, sy * y, h))
    return out


def lwz_frame_bump(x0, y0, M1, eps):
    """LWZ's one-point perturbation in their frame (generator hits the rim at (1, 0)).

    Returns (t, s, p1_expected) for chain_generic with p0 = (x0, y0)."""
    x2 = (1 - eps * eps * x0) / (1 - eps * eps)
    y2 = (-eps * eps * y0) / (1 - eps * eps)
    m = math.atan2(y2, x2)
    d = math.acos(1.0 / math.hypot(x2, y2))
    s = (1 - M1) * (1 - eps * eps)
    p1 = (1 - M1 + x0 * M1, M1 * y0)
    return [m - d, m + d], [s], p1


def lwz_leading(x0, y0, M1, eps):
    """Leading term of LWZ 2022 (delta = 0): change of resistance ~ c eps^3."""
    return ((1 - x0) ** 2.5 * 4 * math.sqrt(2) * (1 - M1) / 3
            * (3 * y0 * y0 - (1 - x0) ** 2) * eps ** 3)
