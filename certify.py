# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Rigorous enclosure of J_inf for a body conv(unit disk x {0} U {P_i}) (arm 8, AMENDMENT-7.md).

J_inf(u) = int_{unit disk} |grad u|^-2 dx, u = upper boundary of the body. The inputs are taken as
exact binary floats. The result is an interval [lo, hi] that contains J_inf of exactly that body.
It rests only on these assumptions: Python integer and Fraction arithmetic is exact, and mpmath's
interval context (mpmath.iv) gives correct outward-rounded enclosures for +, -, *, /, integer
powers, cos and sin. An exact-integer incremental hull and exact_hull's 60-digit rim walk are used
only to *propose* the structure. Every proposed piece is then *verified*, exactly or with
intervals, so a bug in a proposer can only cause a refusal.

Every sign decision on an interval is made from its exact endpoints (lo_frac / hi_frac), never
with mpmath's interval ordering: mpmath 1.3.0 returns None for an undecided comparison, while
mpmath 1.4.x raises ValueError (addendum to AMENDMENT-7.md, 2026-11-28).

Why the pieces below give J_inf exactly (argument written out in AMENDMENT-7.md):
  Every point of the upper surface lies on a supporting plane of the body K. A non-vertical
  supporting plane z = alpha + g.x of K is the only one with gradient g, so pieces that lie on
  different supporting planes have projected regions with disjoint interiors. A supporting plane
  touches the rim circle iff alpha = |g| (margin 0), and then only at one rim point b. So the
  surface consists of
    (T3) faces with margin > 0: exactly the upper-hull faces of the finite set P with
         alpha > |g|, each face = conv(P on that plane);
    (rim) for every rim angle t, the tangent plane z = s(t)(1 - b(t).x) with
         s(t) = max_k s_k(t), s_k(t) = z_k / (1 - p_k.b(t)). It touches the body in a segment
         from b(t) to the apex p_k (a cone ruling) where one k attains the max, and in a
         triangle (T2) at the finitely many angles where two do.
  Up to sets of measure zero (edges, vertices) these regions tile the disk, so
  J_inf = sum over T3 faces area/|g|^2 + sum over T2 triangles area/s^2
          + sum over cone arcs 1/(2 z_k^2) int (1 - p_k.b(t))^3 dt.

What is verified:
  T3: exact integers. Each candidate plane must support every point exactly. Faces are merged by
      exact plane. Each face's area is the exact area of the 2-D convex hull of the points that lie
      exactly on its plane. Completeness is proved exactly: the face areas (margin > 0 and
      margin < 0 alike) must sum to the exact area of the 2-D convex hull of all projected points.
      (Distinct upper faces have disjoint projected interiors and lie inside that hull, so equal
      areas mean no face is missing.)
      A face with margin exactly 0 is refused (degenerate). The T3 total is an exact rational.
  Rim: every event angle t* (apex i hands over to j) is enclosed in an interval I on which
      f_ij(t) = z_j - z_i - (z_j p_i - z_i p_j).b(t) is < 0 at the left end and > 0 at the right
      end, and f_ij' > 0, so t* is its unique root there. The enclosures must be strictly
      increasing around the circle. On every arc and for every other point j, s_j <= s_apex is
      proved. Either it holds exactly (s_j <= s_i on the whole circle), or the arc is split into
      sub-arcs shorter than pi with f_ij <= 0 at both ends and (f_ij' < 0 at the start or
      f_ij' > 0 at the end), which rules out the maximum of the sinusoid f_ij inside the
      sub-arc. At an endpoint where j is the event partner, f_ij = 0 by definition.
  Values: T2 and cone integrals are evaluated in interval arithmetic over the angle enclosures.
      The cone antiderivative uses only sin and cos:
        F(t) = t - 3W + 3(r^2 t / 2 + w W / 2) - (r^2 W - W^3 / 3),
        w = x cos t + y sin t, W = x sin t - y cos t, r^2 = x^2 + y^2,  F' = (1 - w)^3.
  The areas are summed too. pi must lie in the area enclosure (a consistency check that the
  proof does not need).
"""
from __future__ import annotations

import math
from fractions import Fraction

import mpmath

import exact_hull as eh   # used only to propose the rim events (non-rigorous), then verified here

IV_DPS = 70           # interval working precision (decimal digits)
WALK_DPS = 60         # precision of the proposing rim walk
DELTA = "1e-45"       # half-width of each event-angle enclosure
MAX_SUBARC = 1.0      # longest sub-arc (radians) in the envelope proof; must stay below pi
DIGITS = 45           # decimals in the reported bounds


class CertifyError(RuntimeError):
    pass


# ---------------------------------------------------------------------------
# exact integer coordinates and the exact upper hull of the finite set
# ---------------------------------------------------------------------------
def exact_points(points):
    """Deduplicated exact floats -> (float tuples, integer tuples, common denominator D).

    Every coordinate is v = X / D exactly, with D a power of two."""
    pts_f = []
    for p in points:
        q = tuple(float(v) for v in p)
        if q not in pts_f:
            pts_f.append(q)
    D = 1
    for q in pts_f:
        for v in q:
            D = max(D, Fraction(v).denominator)
    pts_i = [tuple(int(Fraction(v) * D) for v in q) for q in pts_f]
    for q, qi in zip(pts_f, pts_i):
        for v, vi in zip(q, qi):
            if Fraction(vi, D) != Fraction(v):
                raise CertifyError("integer conversion is not exact")
    return pts_f, pts_i, D


def _plane(A, B, C):
    """Integer normal n = (B - A) x (C - A) oriented with n_z > 0, or None if vertical."""
    d1 = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
    d2 = (C[0] - A[0], C[1] - A[1], C[2] - A[2])
    n = (d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0])
    if n[2] == 0:
        return None
    if n[2] < 0:
        n = (-n[0], -n[1], -n[2])
    return n


def _key(n, A):
    """Canonical exact key of the plane n.(X - A) = 0: primitive integers (nx, ny, nz, c) with
    nz > 0, where the plane is nx X + ny Y + nz Z = c."""
    c = n[0] * A[0] + n[1] * A[1] + n[2] * A[2]
    g = 0
    for v in (n[0], n[1], n[2], c):
        g = math.gcd(g, abs(v))
    return (n[0] // g, n[1] // g, n[2] // g, c // g)


def _side(key, X):
    """> 0 if X is above the plane, 0 on it, < 0 below (nz > 0)."""
    nx, ny, nz, c = key
    return nx * X[0] + ny * X[1] + nz * X[2] - c


def _supports(key, P):
    return all(_side(key, X) <= 0 for X in P)


def _hull2d_area2(pts):
    """Twice the area of the 2-D convex hull of integer points (exact; Andrew's monotone chain)."""
    pts = sorted(set(pts))
    if len(pts) < 3:
        return 0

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
    hull = lower[:-1] + upper[:-1]
    a2 = 0
    for k in range(len(hull)):
        x1, y1 = hull[k]
        x2, y2 = hull[(k + 1) % len(hull)]
        a2 += x1 * y2 - x2 * y1
    return abs(a2)


def _orient(P, f, p):
    """((B - A) x (C - A)) . (p - A) for the oriented triangle f = (A, B, C) (exact integers)."""
    A, B, C = P[f[0]], P[f[1]], P[f[2]]
    d1 = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
    d2 = (C[0] - A[0], C[1] - A[1], C[2] - A[2])
    n = (d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0])
    q = P[p]
    return n[0] * (q[0] - A[0]) + n[1] * (q[1] - A[1]) + n[2] * (q[2] - A[2]), n


def _upper_planes(pts_i):
    """Proposal: plane keys of the upper faces of the finite set, from an incremental 3-D convex
    hull in exact integer arithmetic (a point is added only if some face sees it strictly).
    Whatever this returns is re-verified by exact_faces (support and completeness), so a bug here
    can only cause a refusal, never a wrong certificate."""
    P = pts_i
    N = len(P)
    if N < 3:
        return []
    a = 0
    b = next((k for k in range(N) if P[k] != P[a]), None)
    if b is None:
        return []

    def cross_nonzero(k):
        A, B, C = P[a], P[b], P[k]
        d1 = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
        d2 = (C[0] - A[0], C[1] - A[1], C[2] - A[2])
        return (d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2],
                d1[0] * d2[1] - d1[1] * d2[0]) != (0, 0, 0)

    c = next((k for k in range(N) if cross_nonzero(k)), None)
    if c is None:
        return []                                   # all points collinear: no faces
    d = next((k for k in range(N) if _orient(P, (a, b, c), k)[0] != 0), None)
    if d is None:                                   # all points coplanar: one face at most
        n = _plane(P[a], P[b], P[c])
        return [] if n is None else [_key(n, P[a])]
    faces = {}
    edges = {}
    nid = [0]

    def add(f):
        fid = nid[0]
        nid[0] += 1
        faces[fid] = f
        for e in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            edges[e] = fid

    def remove(fid):
        f = faces.pop(fid)
        for e in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            if edges.get(e) == fid:
                del edges[e]

    tet = (a, b, c, d)
    for omit in range(4):
        tri = [v for q, v in enumerate(tet) if q != omit]
        w = tet[omit]
        if _orient(P, tri, w)[0] > 0:               # make the omitted vertex lie below: outward
            tri = [tri[0], tri[2], tri[1]]
        add(tuple(tri))
    for p in range(N):
        if p in tet:
            continue
        vis = {fid for fid, f in faces.items() if _orient(P, f, p)[0] > 0}
        if not vis:
            continue                                # inside or on the hull
        horizon = []
        for fid in vis:
            f = faces[fid]
            for u, v in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
                if edges.get((v, u)) not in vis:
                    horizon.append((u, v))
        for fid in vis:
            remove(fid)
        for u, v in horizon:
            add((u, v, p))
    keys = []
    seen = set()
    for f in faces.values():
        _, n = _orient(P, f, f[0])
        if n[2] > 0:
            k = _key(n, P[f[0]])
            if k not in seen:
                seen.add(k)
                keys.append(k)
    return keys


def exact_faces(pts_f, pts_i, D):
    """Exact upper-hull faces of the finite set. Returns (faces, info). Each face is a dict with the
    exact plane key, the indices on it, twice its projected area (integer, units 1/D^2) and the
    margin sign. Raises CertifyError if completeness cannot be proved."""
    N = len(pts_i)
    info = {"proposed_planes": 0, "refuted_planes": 0}
    if N < 3:
        info.update(hull_area2=0, faces_area2=0, complete=True)
        return [], info
    faces = {}
    for key in _upper_planes(pts_i):
        info["proposed_planes"] += 1
        if key in faces:
            continue
        if _supports(key, pts_i):                   # exact: every point on or below the plane
            faces[key] = None
        else:
            info["refuted_planes"] += 1             # dropped; completeness below then decides
    out = []
    total2 = 0
    for key in faces:
        on = [k for k in range(N) if _side(key, pts_i[k]) == 0]
        a2 = _hull2d_area2([(pts_i[k][0], pts_i[k][1]) for k in on])
        if a2 == 0:
            continue
        nx, ny, nz, c = key
        # Real units: X = D x, so the plane is nx x + ny y + nz z = c / D, i.e.
        # z = alpha + g.x with alpha = c / (D nz) and g = (-nx / nz, -ny / nz). Since nz > 0,
        # margin = alpha - |g| has the sign of c / D - sqrt(nx^2 + ny^2).
        lhs = Fraction(c, D)
        r2 = nx * nx + ny * ny
        if lhs < 0 or (lhs == 0 and r2 > 0):
            msign = -1
        else:
            d = lhs * lhs - r2
            msign = (d > 0) - (d < 0)
        if msign == 0:
            raise CertifyError("an upper-hull face touches the rim circle (margin exactly 0)")
        out.append({"key": key, "on": on, "area2": a2, "margin_sign": msign})
        total2 += a2
    hull2 = _hull2d_area2([(q[0], q[1]) for q in pts_i])
    info.update(hull_area2=hull2, faces_area2=total2, complete=(hull2 == total2))
    if hull2 != total2:
        raise CertifyError(f"upper-hull faces do not cover the projected hull exactly "
                           f"(2*area: faces {total2} vs hull {hull2}, units 1/D^2)")
    return out, info


def t3_value(faces, D):
    """Exact sum over margin > 0 faces of area / |g|^2, and their exact total area."""
    val = Fraction(0)
    area = Fraction(0)
    for f in faces:
        if f["margin_sign"] < 0:
            continue
        nx, ny, nz, c = f["key"]
        g2 = Fraction(nx * nx + ny * ny, nz * nz)
        if g2 == 0:
            raise CertifyError("horizontal face: J_inf is infinite")
        a = Fraction(f["area2"], 2 * D * D)
        area += a
        val += a / g2
    return val, area


# ---------------------------------------------------------------------------
# intervals
# ---------------------------------------------------------------------------
iv = mpmath.iv


def _ivfrac(q: Fraction):
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def certainly_pos(x) -> bool:
    """True only if every point of the interval x is > 0.

    Decided from the exact lower endpoint, never with mpmath's interval ordering: for an undecided
    comparison mpmath 1.3.0 returns None but mpmath 1.4.x raises ValueError."""
    return lo_frac(x) > 0


def certainly_neg(x) -> bool:
    """True only if every point of the interval x is < 0 (exact upper endpoint; see certainly_pos)."""
    return hi_frac(x) < 0


def _raw_to_fraction(raw) -> Fraction:
    sign, man, exp, bc = raw
    man = int(man)
    if man == 0:
        if exp == 0 and bc == 0:
            return Fraction(0)
        raise CertifyError("infinite or undefined interval endpoint")
    v = Fraction(man) * (Fraction(2) ** int(exp))
    return -v if sign else v


def lo_frac(x) -> Fraction:
    """Exact lower endpoint of an mpmath.iv interval."""
    return _raw_to_fraction(x._mpi_[0])


def hi_frac(x) -> Fraction:
    """Exact upper endpoint of an mpmath.iv interval."""
    return _raw_to_fraction(x._mpi_[1])


def round_out(q: Fraction, down: bool, digits: int = DIGITS) -> str:
    """Decimal string of q rounded outward: down for a lower bound, up for an upper bound."""
    s = q * 10 ** digits
    n = math.floor(s) if down else math.ceil(s)
    neg = n < 0
    st = str(abs(n)).rjust(digits + 1, "0")
    return ("-" if neg else "") + st[:-digits] + "." + st[-digits:]


def _rim_events(pts_f):
    """Proposal (non-rigorous): exact_hull's 60-digit rim walk. Returns start apex, events as
    (i, j, angle string), and the start angle as a string."""
    with mpmath.workdps(WALK_DPS):
        P = [tuple(mpmath.mpf(v) for v in q) for q in pts_f]
        start, events, t0 = eh.rim_walk(P)
        return (start, [(i, j, mpmath.nstr(th, WALK_DPS - 2)) for i, j, th in events],
                mpmath.nstr(t0, 30))


def certify(points) -> dict:
    """Interval enclosure of J_inf of conv(disk U points), with every check recorded."""
    pts_f, pts_i, D = exact_points(points)
    N = len(pts_f)
    for x, y, z in pts_f:
        if not (z > 0 and Fraction(x) ** 2 + Fraction(y) ** 2 < 1):
            raise CertifyError("point outside the admissible region")
    faces, finfo = exact_faces(pts_f, pts_i, D)
    t3v, t3a = t3_value(faces, D)
    start, events, t0s = _rim_events(pts_f)

    old = iv.dps
    iv.dps = IV_DPS
    try:
        Pv = [tuple(_ivfrac(Fraction(v)) for v in q) for q in pts_f]
        Pq = [tuple(Fraction(v) for v in q) for q in pts_f]
        delta = iv.mpf(DELTA)
        two_pi = 2 * iv.pi
        t0 = iv.mpf(t0s)              # an enclosure of the start angle; any point of it serves
        end = t0 + two_pi

        def trig(I):
            return iv.cos(I), iv.sin(I)

        def fvals(i, j, cs):
            """Enclosures of f_ij and f_ij' from enclosures (cos t, sin t)."""
            c, s = cs
            xi, yi, zi = Pv[i]
            xj, yj, zj = Pv[j]
            vx, vy = zj * xi - zi * xj, zj * yi - zi * yj
            return (zj - zi) - (vx * c + vy * s), vx * s - vy * c

        # 1. event enclosures: unique sign change of f_ij inside each
        enc = []
        for i, j, ths in events:
            I = iv.mpf(ths) + iv.mpf((-1, 1)) * delta
            f_lo, _ = fvals(i, j, trig(I.a))
            f_hi, _ = fvals(i, j, trig(I.b))
            _, fp = fvals(i, j, trig(I))
            if not (certainly_neg(f_lo) and certainly_pos(f_hi) and certainly_pos(fp)):
                raise CertifyError(f"event {i}->{j} at {ths[:20]} could not be enclosed")
            enc.append(I)
        prev_hi = hi_frac(t0)
        for I in enc:
            if not lo_frac(I) > prev_hi:
                raise CertifyError("event enclosures are not strictly increasing")
            prev_hi = hi_frac(I)
        if not prev_hi < lo_frac(end):
            raise CertifyError("the last event enclosure reaches the end of the circle")
        cur = start
        for i, j, _ in events:
            if i != cur:
                raise CertifyError("the event chain is broken")
            cur = j
        if cur != start:
            raise CertifyError("the rim walk does not close")

        # arcs: (apex, start enclosure, end enclosure, partner at start, partner at end,
        #        approximate start and end angles for choosing the split points)
        with mpmath.workdps(WALK_DPS):
            t0_f = mpmath.mpf(t0s)
            ev_f = [mpmath.mpf(ths) for _, _, ths in events]
            end_f = t0_f + 2 * mpmath.pi
        arcs = []
        if not events:
            arcs.append((start, t0, end, None, None, t0_f, end_f))
        else:
            arcs.append((start, t0, enc[0], None, events[0][1], t0_f, ev_f[0]))
            for q, (i, j, _) in enumerate(events):
                last = q + 1 == len(events)
                arcs.append((j, enc[q], end if last else enc[q + 1], i,
                             None if last else events[q + 1][1],
                             ev_f[q], end_f if last else ev_f[q + 1]))

        # 2. envelope proof: s_j <= s_apex on every arc, for every other point j
        n_exact_skip = n_sub = 0
        for apex, Ia, Ib, pa, pb, ta_f, tb_f in arcs:
            with mpmath.workdps(WALK_DPS):
                nsplit = max(1, int(mpmath.ceil((tb_f - ta_f) / MAX_SUBARC)))
                cut_str = [mpmath.nstr(ta_f + (tb_f - ta_f) * q / nsplit, 50) for q in range(1, nsplit)]
            cuts = [Ia] + [iv.mpf(s) for s in cut_str] + [Ib]
            cut_trig = [trig(C) for C in cuts]
            xi, yi, zi = Pq[apex]
            for j in range(N):
                if j == apex:
                    continue
                xj, yj, zj = Pq[j]
                vx, vy = zj * xi - zi * xj, zj * yi - zi * yj
                dz = zj - zi
                v2 = vx * vx + vy * vy
                if dz <= 0 and dz * dz >= v2:
                    n_exact_skip += 1          # dz <= -|v|: s_j <= s_apex on the whole circle
                    continue
                if dz >= 0 and dz * dz >= v2:
                    raise CertifyError("a point dominates an envelope apex on the whole circle")
                vals = [fvals(apex, j, cs) for cs in cut_trig]
                for q in range(len(cuts) - 1):
                    n_sub += 1
                    fa, fpa = vals[q]
                    fb, fpb = vals[q + 1]
                    a_zero = (q == 0 and j == pa)
                    b_zero = (q == len(cuts) - 2 and j == pb)
                    if a_zero and not certainly_neg(fpa):
                        raise CertifyError("the partner at an arc start is not falling behind")
                    if b_zero and not certainly_pos(fpb):
                        raise CertifyError("the partner at an arc end is not overtaking")
                    ok_a = a_zero or certainly_neg(fa)
                    ok_b = b_zero or certainly_neg(fb)
                    no_max = certainly_neg(fpa) or certainly_pos(fpb)
                    if not (ok_a and ok_b and no_max):
                        raise CertifyError(f"envelope not proved: apex {apex}, point {j}")

        # 3. values
        def F(i, T):
            x, y, _ = Pv[i]
            c, s = trig(T)
            w = x * c + y * s
            W = x * s - y * c
            r2 = x * x + y * y
            return T - 3 * W + 3 * (r2 * T / 2 + w * W / 2) - (r2 * W - W ** 3 / 3), W

        cone_v = iv.mpf(0)
        cone_a = iv.mpf(0)
        for apex, Ia, Ib, _, _, _, _ in arcs:
            Fa, Wa = F(apex, Ia)
            Fb, Wb = F(apex, Ib)
            z = Pv[apex][2]
            cone_v += (Fb - Fa) / (2 * z * z)
            cone_a += ((Ib - Ia) - (Wb - Wa)) / 2
        t2_v = iv.mpf(0)
        t2_a = iv.mpf(0)
        for (i, j, _), I in zip(events, enc):
            bx, by = trig(I)
            xi, yi, zi = Pv[i]
            xj, yj, _ = Pv[j]
            det = (xj - xi) * (by - yi) - (yj - yi) * (bx - xi)
            if certainly_pos(det):
                area = det / 2
            elif certainly_neg(det):
                area = -det / 2
            else:
                raise CertifyError("degenerate T2 triangle")
            s = zi / (1 - xi * bx - yi * by)
            t2_v += area / (s * s)
            t2_a += area
        total = _ivfrac(t3v) + t2_v + cone_v
        area = _ivfrac(t3a) + t2_a + cone_a
        pi_iv = iv.pi
        lo, hi = lo_frac(total), hi_frac(total)
        a_lo, a_hi = lo_frac(area), hi_frac(area)
        if not (a_lo <= lo_frac(pi_iv) and hi_frac(pi_iv) <= a_hi):
            raise CertifyError(f"the areas do not enclose pi: [{float(a_lo)}, {float(a_hi)}]")
    finally:
        iv.dps = old

    return {
        "lo": round_out(lo, True), "hi": round_out(hi, False),
        "width": float(hi - lo), "lo_frac": lo, "hi_frac": hi,
        "n_points": N, "D_log2": D.bit_length() - 1,
        "max_height_le_1": all(Fraction(q[2]) <= 1 for q in pts_f),
        "n_t3_faces": sum(1 for f in faces if f["margin_sign"] > 0),
        "n_hull_faces": len(faces),
        "n_t2": len(events), "n_arcs": len(arcs),
        "t3_float": float(t3v), "t2_float": float((lo_frac(t2_v) + hi_frac(t2_v)) / 2),
        "cones_float": float((lo_frac(cone_v) + hi_frac(cone_v)) / 2),
        "faces": finfo,
        "envelope": {"exact_skips": n_exact_skip, "subarc_checks": n_sub},
        "area_lo": round_out(a_lo, True), "area_hi": round_out(a_hi, False),
        "mpmath_version": mpmath.__version__,
    }
