# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Exact-rim, high-precision evaluator of J_inf for bodies conv(unit disk x {0} U {P_i}).

Arm 6 of newton-tall-bodies (AMENDMENT-5.md), fixed under AMENDMENT-6.md. It shares no code
with newton_hull.py, verify_poly.py, conefix.py or straddle.py, and it never samples the rim
circle.

Problem (concave convention): J_inf(u) = int_{unit disk} |grad u|^-2 dx, u concave, 0 <= u <= 1.
For u = upper boundary of conv(disk U {P_i}), P_i = (p_i, z_i), |p_i| < 1, z_i > 0, the
surface consists of
  * T3: facets spanned by >= 3 points whose plane z = alpha + g.x satisfies alpha >= |g|
        (so it lies above the rim circle). These are exactly the facets of the upper hull of
        the finite point set with that property.
  * T2: at an angle theta* where the cone apex changes from P_i to P_j, the triangle
        (p_i, p_j, b(theta*)) on the plane tangent to the rim at b(theta*); there
        |grad u| = s(theta*), with s_k(theta) = z_k / (1 - p_k . b(theta)).
  * cones: apex P_i over the rim arc where s_i is the largest s_k. On it
        |grad u| = s_i(theta), and the piece contributes 1/(2 z_i^2) int (1 - p_i.b)^3 dtheta.
The rim envelope is walked exactly. s_j > s_i exactly where
  f(theta) = z_j - z_i - (z_j p_i - z_i p_j) . b(theta) > 0,
and with v = z_j p_i - z_i p_j, c = (z_j - z_i) / |v|:
  c >= 1   -> s_j >= s_i on the whole circle (P_j dominates P_i; impossible if P_i is the
              current envelope winner, so it raises),
  c <= -1  -> s_j <= s_i on the whole circle (P_j never overtakes P_i),
  otherwise P_j overtakes P_i at theta = atan2(v) + acos(c).
AMENDMENT-6.md: the version run in arm 6 (commit eab7a69) had these two branches swapped. A
dominated point raised ExactHullError instead of being skipped. The swapped branch could only
raise, never change a value: a run that completed never reached it, and the c >= 1 case is
excluded for every completed run by the arc-midpoint envelope check below.
Only the upper hull of the *finite* point set uses Qhull (in floats). Every facet it returns is
then re-checked at DPS digits: it must support every point, and its plane must clear the
circle. The pieces must tile the disk (area pi).

All inputs are taken as exact binary floats. Everything else runs in mpmath at DPS digits.
"""
from __future__ import annotations

import math

import mpmath
import numpy as np

DPS = 60
TIE_T = "1e-40"      # angles closer than this count as the same event
TIE_REL = "1e-45"    # relative slack in the envelope check
SUPPORT_TOL = "1e-12"  # largest tolerated height of a point above a Qhull facet. Qhull decides the
                       # triangulation of near-coplanar point sets in floats; a wrong diagonal
                       # leaves a point ~1e-16 above a facet and moves the value by about that
                       # much. The largest violation is always reported (max_support_violation).
TWO_PI_F = 2.0 * math.pi


class ExactHullError(RuntimeError):
    pass


# ---------------------------------------------------------------------------
# body definitions (identical float arithmetic to the optimiser's symmetry images)
# ---------------------------------------------------------------------------
def dihedral_images(params, k: int, tol: float = 1e-11):
    """Images (x, y, z) of params (rho, phi, z) under D_k, in the same order and with the same
    float operations and duplicate tolerance as newton_hull.Sym.images (body definition)."""
    out = []
    for rho, phi, z in params:
        seen = []
        for m in range(k):
            for s in (1, -1):
                a = s * phi + TWO_PI_F * m / k
                x, y = rho * math.cos(a), rho * math.sin(a)
                if any(abs(x - u) < tol and abs(y - v) < tol for u, v in seen):
                    continue
                seen.append((x, y))
                out.append((float(x), float(y), float(z)))
    return out


# ---------------------------------------------------------------------------
# pieces
# ---------------------------------------------------------------------------
def _cone_F(r, u):
    """Antiderivative in u of (1 - r cos u)^3 (polar form, derived independently)."""
    su = mpmath.sin(u)
    return u - 3 * r * su + 3 * r * r * (u / 2 + mpmath.sin(2 * u) / 4) - r ** 3 * (su - su ** 3 / 3)


def cone_piece(pt, ta, tb):
    """(value, area) of the cone with apex pt = (x, y, z) over the rim arc [ta, tb]."""
    x, y, z = pt
    r = mpmath.sqrt(x * x + y * y)
    phi = mpmath.atan2(y, x) if r != 0 else mpmath.mpf(0)
    ua, ub = ta - phi, tb - phi
    val = (_cone_F(r, ub) - _cone_F(r, ua)) / (2 * z * z)
    area = ((ub - ua) - r * (mpmath.sin(ub) - mpmath.sin(ua))) / 2
    return val, area


def _s(pt, t):
    x, y, z = pt
    return z / (1 - x * mpmath.cos(t) - y * mpmath.sin(t))


def _next_entry(pi, pj, t, tie_t):
    """Smallest angle > t where s_j starts to exceed s_i, or None if it never does.

    s_j > s_i  <=>  dz - v.b(theta) > 0, with dz = z_j - z_i and v = z_j p_i - z_i p_j.
    """
    xi, yi, zi = pi
    xj, yj, zj = pj
    vx, vy = zj * xi - zi * xj, zj * yi - zi * yj
    nv = mpmath.sqrt(vx * vx + vy * vy)
    dz = zj - zi
    if nv == 0:
        if dz > 0:
            raise ExactHullError("a point dominates the current apex everywhere")
        return None
    c = dz / nv
    if c >= 1:
        # dz >= |v| >= v.b for every b: s_j >= s_i on the whole circle (AMENDMENT-6 fix)
        raise ExactHullError("a point dominates the current apex everywhere")
    if c <= -1:
        # dz <= -|v| <= v.b for every b: s_j <= s_i on the whole circle (AMENDMENT-6 fix)
        return None
    ent = mpmath.atan2(vy, vx) + mpmath.acos(c)
    two_pi = 2 * mpmath.pi
    m = mpmath.ceil((t - ent) / two_pi)
    te = ent + m * two_pi
    if te <= t + tie_t:
        te += two_pi
    return te


def rim_walk(P, theta0=None):
    """Exact upper envelope of s_k on the circle. Returns (start winner, events), events =
    [(i, j, theta)] in increasing theta within [theta0, theta0 + 2 pi)."""
    N = len(P)
    tie_t = mpmath.mpf(TIE_T)
    rel = mpmath.mpf(TIE_REL)
    t0 = mpmath.mpf("0.1234567891") if theta0 is None else mpmath.mpf(theta0)
    end = t0 + 2 * mpmath.pi
    vals = [_s(p, t0) for p in P]
    order = sorted(range(N), key=lambda i: vals[i], reverse=True)
    if N > 1 and vals[order[0]] - vals[order[1]] <= rel * vals[order[0]]:
        raise ExactHullError("tie at the start angle")
    start = cur = order[0]
    t = t0
    events = []
    h = mpmath.mpf(10) ** (-(mpmath.mp.dps // 2))
    while True:
        best_t, cands = None, []
        for j in range(N):
            if j == cur:
                continue
            te = _next_entry(P[cur], P[j], t, tie_t)
            if te is None:
                continue
            if best_t is None or te < best_t - tie_t:
                best_t, cands = te, [j]
            elif abs(te - best_t) <= tie_t:
                cands.append(j)
        if best_t is None or best_t >= end - tie_t:
            break
        if len(cands) > 1:
            after = sorted(((_s(P[j], best_t + h), j) for j in cands), reverse=True)
            if after[0][0] - after[1][0] <= rel * after[0][0]:
                raise ExactHullError("degenerate tie in the rim envelope")
            nxt = after[0][1]
        else:
            nxt = cands[0]
        events.append((cur, nxt, best_t))
        cur, t = nxt, best_t
        if len(events) > 20 * N + 20:
            raise ExactHullError("rim walk did not terminate")
    if cur != start:
        raise ExactHullError("rim walk did not close")
    return start, events, t0


def _arcs(start, events, t0):
    """[(apex, ta, tb)] covering [t0, t0 + 2 pi)."""
    end = t0 + 2 * mpmath.pi
    if not events:
        return [(start, t0, end)]
    arcs = [(start, t0, events[0][2])]
    for q, (_, j, th) in enumerate(events):
        tb = events[q + 1][2] if q + 1 < len(events) else end
        arcs.append((j, th, tb))
    return arcs


def _upper_facets(Pf):
    """Index triples of the upper facets of the finite point set (Qhull, floats)."""
    N = len(Pf)
    if N < 3:
        return []
    if N == 3:
        return [(0, 1, 2)]
    from scipy.spatial import ConvexHull
    X = np.vstack([np.asarray(Pf, dtype=float), [[0.0, 0.0, -1.0]]])
    hull = ConvexHull(X)
    out = []
    for simp, eq in zip(hull.simplices, hull.equations):
        if N in simp or eq[2] <= 0:
            continue
        out.append(tuple(int(v) for v in simp))
    return out


def evaluate(points, dps: int = DPS, theta0=None) -> dict:
    """J_inf of conv(disk U points) at dps digits, with structure checks."""
    pts_f = []
    for p in points:
        q = tuple(float(v) for v in p)
        if q not in pts_f:
            pts_f.append(q)
    with mpmath.workdps(dps):
        P = [tuple(mpmath.mpf(v) for v in q) for q in pts_f]
        rel = mpmath.mpf(TIE_REL)
        for x, y, z in P:
            if not (z > 0 and x * x + y * y < 1):
                raise ExactHullError("point outside the admissible region")
        start, events, t0 = rim_walk(P, theta0)
        arcs = _arcs(start, events, t0)
        # envelope check at the middle of every arc
        for apex, ta, tb in arcs:
            tm = (ta + tb) / 2
            sa = _s(P[apex], tm)
            smax = max(_s(p, tm) for p in P)
            if smax > sa * (1 + rel):
                raise ExactHullError("envelope check failed at an arc midpoint")
        cone_val = cone_area = mpmath.mpf(0)
        for apex, ta, tb in arcs:
            v, a = cone_piece(P[apex], ta, tb)
            cone_val += v
            cone_area += a
        t2_val = t2_area = mpmath.mpf(0)
        for i, j, th in events:
            bx, by = mpmath.cos(th), mpmath.sin(th)
            (xi, yi, _), (xj, yj, _) = P[i], P[j]
            det = (xj - xi) * (by - yi) - (yj - yi) * (bx - xi)
            s = (_s(P[i], th) + _s(P[j], th)) / 2
            t2_area += abs(det) / 2
            t2_val += abs(det) / 2 / (s * s)
        t3_val = t3_area = mpmath.mpf(0)
        n_t3 = n_drop = 0
        min_margin_kept = None
        max_violation = mpmath.mpf(0)
        for (ia, ib, ic) in _upper_facets(pts_f):
            (ax, ay, az), (bx_, by_, bz), (cx, cy, cz) = P[ia], P[ib], P[ic]
            d1x, d1y, d1z = bx_ - ax, by_ - ay, bz - az
            d2x, d2y, d2z = cx - ax, cy - ay, cz - az
            det = d1x * d2y - d1y * d2x
            if abs(det) <= mpmath.mpf(10) ** (-(dps - 15)):
                continue                       # vertical or degenerate: no projected area
            gx = (d1z * d2y - d2z * d1y) / det
            gy = (d1x * d2z - d2x * d1z) / det
            alpha = az - gx * ax - gy * ay
            g2 = gx * gx + gy * gy
            margin = alpha - mpmath.sqrt(g2)
            if margin < 0:
                n_drop += 1                    # the circle rises above this plane: not a face
                continue
            if g2 == 0:
                raise ExactHullError("horizontal facet: J_inf is infinite")
            viol = max(z - (alpha + gx * x + gy * y) for x, y, z in P)
            if viol > max_violation:
                max_violation = viol
            if viol > mpmath.mpf(SUPPORT_TOL):
                raise ExactHullError(f"upper-hull facet does not support every point ({mpmath.nstr(viol, 5)})")
            n_t3 += 1
            min_margin_kept = margin if min_margin_kept is None else min(min_margin_kept, margin)
            t3_area += abs(det) / 2
            t3_val += abs(det) / 2 / g2
        total_area = t3_area + t2_area + cone_area
        tiling_error = total_area - mpmath.pi
        if abs(tiling_error) > mpmath.mpf(10) ** (-(dps - 20)):
            raise ExactHullError(f"pieces do not tile the disk (error {mpmath.nstr(tiling_error, 5)})")
        value = t3_val + t2_val + cone_val
        return {"value": value, "value_str": mpmath.nstr(value, dps - 10),
                "value_float": float(value),
                "dps": dps, "n_points": len(P), "max_height": float(max(p[2] for p in pts_f)),
                "max_radius": float(max(math.hypot(p[0], p[1]) for p in pts_f)), "n_t3": n_t3, "n_t3_dropped": n_drop,
                "n_t2": len(events), "n_cones": len(arcs),
                "tiling_error": mpmath.nstr(tiling_error, 5),
                "max_support_violation": mpmath.nstr(max_violation, 5),
                "min_kept_rim_margin": None if min_margin_kept is None else mpmath.nstr(min_margin_kept, 5),
                "parts": {"t3": mpmath.nstr(t3_val, 30), "t2": mpmath.nstr(t2_val, 30),
                          "cones": mpmath.nstr(cone_val, 30)}}


def evaluate_twice(points, dps_lo: int = 60, dps_hi: int = 90, theta0=None) -> dict:
    """Evaluate at two precisions; the difference measures rounding (should be < 1e-45)."""
    lo = evaluate(points, dps_lo, theta0)
    hi = evaluate(points, dps_hi, theta0)
    with mpmath.workdps(dps_hi):
        diff = hi["value"] - lo["value"]
    out = {k: v for k, v in hi.items() if k != "value"}
    out["value_lo_str"] = lo["value_str"]
    out["precision_diff"] = mpmath.nstr(diff, 5)
    out["precision_diff_float"] = float(abs(diff))
    out["same_structure"] = all(lo[k] == hi[k] for k in ("n_t3", "n_t2", "n_cones", "n_t3_dropped"))
    return out
