# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Gate F0c for arm 12 (AMENDMENT-11.md): the finite-height floor tested on random NON-radial bodies.

Both referee reports on arm 12 (GRADE-RUN12-REVIEW.md, concession 4) said the repository's own tests
covered only radial bodies, and that a random-body test should be added before any further
finite-height claim. This file is that test. It does not import any cost function into its own
geometry: every body here is concave and piecewise linear,

    u(x) = min( cap, min_i (c_i - g_i . x) ),   c_i >= |g_i|   (so u >= 0 on the unit disk D),

so its level sets {u >= t} are convex polygons cut by the disk, and their area A(t) and perimeter
P(t) are computed EXACTLY (up to rounding) by clipping half-planes and summing the pieces of the
boundary inside and outside the circle. The true drag F(u) = int_D 1/(1+|grad u|^2) is also exact:
the flat top counts 1 per unit area and the part of D where plane i is lowest counts
1/(1+|g_i|^2).

What it checks, on 27 bodies (pyramids, ridges whose level sets are thin strips, tangent-plane
wedges, and a 48-sided polygonal cone):
  1. the geometry helper against closed forms, and against Monte Carlo on the bodies;
  2. the two perimeter facts Theorem F1 uses, at random heights: P(t) <= U(A(t)) for the
     elementary and Bogosel U, and the coupling inequality P(t) <= t w(t) + 2 A(t), w = -A'(t);
  3. that the cost finite_bound.path_cost gives each body's own area path is at most its true F,
     on a coarse grid and on the production grid (N, Mg) = (100, 8000);
  4. that the programme finite_bound.dp is never above such a path, and that the bounds at fixed
     heights M = 1 and M = 3 are below every body of height at most M.
Thresholds are never hand-guessed: every assertion compares to an exact value, a closed form,
a Monte Carlo estimate with a stated tolerance, or one side of a proved inequality.
"""
import math
import unittest

import numpy as np

import coupled_bound as cb
import finite_bound as fb

PI = math.pi
TWO_PI = 2.0 * PI
SQUARE = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]   # counter-clockwise, contains D


# ---------------------------------------------------------------------------------------------
# exact geometry: convex polygon (from half-planes) intersected with the unit disk
# ---------------------------------------------------------------------------------------------
def clip(poly, ax, ay, b):
    """Sutherland-Hodgman: keep the part of the CCW polygon where ax*x + ay*y <= b."""
    out = []
    n = len(poly)
    for k in range(n):
        px, py = poly[k]
        qx, qy = poly[(k + 1) % n]
        fp = ax * px + ay * py - b
        fq = ax * qx + ay * qy - b
        if fp <= 0.0:
            out.append((px, py))
        if (fp < 0.0 < fq) or (fq < 0.0 < fp):
            s = fp / (fp - fq)
            out.append((px + s * (qx - px), py + s * (qy - py)))
    return out


def halfplane_polygon(hps):
    """The square [-2, 2]^2 cut by every half-plane (ax, ay, b): ax*x + ay*y <= b."""
    poly = list(SQUARE)
    for ax, ay, b in hps:
        poly = clip(poly, ax, ay, b)
        if len(poly) < 3:
            return []
    return poly


def _inside_interval(px, py, qx, qy):
    """Parameters [lo, hi] of the segment p + s (q - p), 0 <= s <= 1, inside the unit circle."""
    dx, dy = qx - px, qy - py
    a = dx * dx + dy * dy
    if a == 0.0:
        return None
    b = 2.0 * (px * dx + py * dy)
    c = px * px + py * py - 1.0
    disc = b * b - 4.0 * a * c
    if disc <= 0.0:
        return None
    sq = math.sqrt(disc)
    lo = max(0.0, (-b - sq) / (2.0 * a))
    hi = min(1.0, (-b + sq) / (2.0 * a))
    if hi <= lo:
        return None
    return lo, hi


def _sector(x, y):
    """Signed area of the unit-disk sector from direction x to direction y (|angle| < pi)."""
    return 0.5 * math.atan2(x[0] * y[1] - x[1] * y[0], x[0] * y[0] + x[1] * y[1])


def disk_cap(poly):
    """(area, perimeter) of (convex CCW polygon) intersected with the unit disk.

    Area: the signed fan from the centre; a boundary piece inside the circle adds its triangle,
    a piece outside adds the sector it subtends. Perimeter: the pieces inside the circle, plus
    the counter-clockwise arc from where the boundary leaves the circle to where it comes back."""
    n = len(poly)
    if n < 3:
        return 0.0, 0.0
    area = 0.0
    pieces = []
    for k in range(n):
        p = poly[k]
        q = poly[(k + 1) % n]
        iv = _inside_interval(p[0], p[1], q[0], q[1])
        if iv is None:
            area += _sector(p, q)
            continue
        lo, hi = iv
        x = (p[0] + lo * (q[0] - p[0]), p[1] + lo * (q[1] - p[1]))
        y = (p[0] + hi * (q[0] - p[0]), p[1] + hi * (q[1] - p[1]))
        if lo > 0.0:
            area += _sector(p, x)
        area += 0.5 * (x[0] * y[1] - x[1] * y[0])
        if hi < 1.0:
            area += _sector(y, q)
        pieces.append((x, y))
    if not pieces:                      # the polygon contains D, or misses it
        return (PI, TWO_PI) if area > 0.5 * PI else (0.0, 0.0)
    per = 0.0
    m = len(pieces)
    for k in range(m):
        x, y = pieces[k]
        per += math.hypot(y[0] - x[0], y[1] - x[1])
        nx = pieces[(k + 1) % m][0]
        if math.hypot(nx[0] - y[0], nx[1] - y[1]) > 1e-12:
            per += (math.atan2(nx[1], nx[0]) - math.atan2(y[1], y[0])) % TWO_PI
    return area, per


# ---------------------------------------------------------------------------------------------
# piecewise-linear concave bodies
# ---------------------------------------------------------------------------------------------
class Body:
    def __init__(self, name, s, ang, c, cap):
        self.name = name
        self.s = [float(v) for v in s]
        self.g = [(si * math.cos(a), si * math.sin(a)) for si, a in zip(self.s, ang)]
        self.c = [float(v) for v in c]
        self.cap = float(cap)
        for si, ci in zip(self.s, self.c):
            assert ci >= si, "a plane would go negative on D"

    def u(self, x, y):
        """Vectorised height at points (x, y) of D, and the index of the active plane (-1 = top)."""
        vals = np.stack([ci - gx * x - gy * y for (gx, gy), ci in zip(self.g, self.c)])
        k = np.argmin(vals, axis=0)
        low = vals[k, np.arange(vals.shape[1])]
        k = np.where(low >= self.cap, -1, k)
        return np.minimum(low, self.cap), k

    def level(self, t):
        """(area, perimeter) of {u >= t}, 0 < t <= cap."""
        return disk_cap(halfplane_polygon([(gx, gy, ci - t) for (gx, gy), ci in zip(self.g, self.c)]))

    def A(self, t):
        if t <= 0.0:
            return PI
        if t > self.cap:
            return 0.0
        return self.level(t)[0]

    def F(self):
        """Exact drag, and the total area of the pieces (must be pi)."""
        top = self.A(self.cap)
        total, parts = top, top
        for i, ((gx, gy), ci) in enumerate(zip(self.g, self.c)):
            hps = [(-gx, -gy, self.cap - ci)]                       # plane i at most cap
            for j, ((hx, hy), cj) in enumerate(zip(self.g, self.c)):
                if j != i:
                    hps.append((hx - gx, hy - gy, cj - ci))          # plane i at most plane j
            a = disk_cap(halfplane_polygon(hps))[0]
            parts += a
            total += a / (1.0 + self.s[i] ** 2)
        return total, parts


def _umax(s, ang, c):
    """Largest min-of-planes value over a grid of D (only used to choose a cap with a real top)."""
    g = np.linspace(-1.0, 1.0, 241)
    X, Y = np.meshgrid(g, g)
    inside = X * X + Y * Y <= 1.0
    x, y = X[inside], Y[inside]
    vals = np.min(np.stack([ci - si * (math.cos(a) * x + math.sin(a) * y)
                            for si, a, ci in zip(s, ang, c)]), axis=0)
    return float(vals.max())


def make_body(rng, kind, idx):
    if kind == "pyramid":
        k = int(rng.integers(3, 8))
        ang = np.sort(rng.uniform(0.0, TWO_PI, k))
        s = rng.uniform(0.4, 4.0, k)
        c = s * (1.0 + rng.uniform(0.0, 0.25, k))
    elif kind == "ridge":                       # level sets are thin, nearly straight strips
        a0 = rng.uniform(0.0, TWO_PI)
        ang = np.array([a0, a0 + PI + rng.normal(0.0, 0.1)])
        s = rng.uniform(0.5, 5.0, 2)
        c = s * (1.0 + rng.uniform(0.0, 0.1, 2))
    elif kind == "tangent":                     # every plane reaches 0 at a point of the rim
        k = int(rng.integers(2, 6))
        ang = rng.uniform(0.0, TWO_PI, k)
        s = rng.uniform(0.3, 3.0, k)
        c = s.copy()
    else:
        raise ValueError(kind)
    umax = _umax(s, ang, c)
    cap = rng.uniform(0.25, 0.9) * umax
    body = Body("%s-%d" % (kind, idx), s, ang, c, cap)
    for _ in range(40):
        if body.A(body.cap) > 1e-4:
            break
        body.cap *= 0.8
    return body


def polycone(k=48, slope=1.2, cap_frac=0.7):
    ang = TWO_PI * np.arange(k) / k
    s = np.full(k, slope)
    return Body("polycone-%d" % k, s, ang, s.copy(), cap_frac * slope)


def all_bodies():
    rng = np.random.default_rng(20261201)
    out = []
    for kind, n in (("pyramid", 10), ("ridge", 8), ("tangent", 8)):
        for i in range(n):
            out.append(make_body(rng, kind, i))
    out.append(polycone())
    return out


_U = {}


def U_fn(kind, Mg):
    key = (kind, Mg)
    if key not in _U:
        _U[key] = np.asarray(fb.U_KINDS[kind](cb.area_grid(Mg)), dtype=float)
    arr = _U[key]
    return lambda a: arr


# ---------------------------------------------------------------------------------------------
class Geometry(unittest.TestCase):
    def test_closed_forms(self):
        # half-plane x <= c: area pi - (acos c - c sqrt(1-c^2)), perimeter chord + long arc
        for cc in (-0.7, -0.2, 0.0, 0.35, 0.9):
            a, p = disk_cap(halfplane_polygon([(1.0, 0.0, cc)]))
            self.assertAlmostEqual(a, PI - (math.acos(cc) - cc * math.sqrt(1 - cc * cc)), places=12)
            self.assertAlmostEqual(p, 2 * math.sqrt(1 - cc * cc) + TWO_PI - 2 * math.acos(cc), places=12)
        # strip |y| <= e, rotated by 0.3 rad: area 2(e sqrt(1-e^2) + asin e), perimeter 4 sqrt(1-e^2) + 4 asin e
        th = 0.3
        nx, ny = -math.sin(th), math.cos(th)
        for e in (0.01, 0.2, 0.6):
            a, p = disk_cap(halfplane_polygon([(nx, ny, e), (-nx, -ny, e)]))
            self.assertAlmostEqual(a, 2 * (e * math.sqrt(1 - e * e) + math.asin(e)), places=12)
            self.assertAlmostEqual(p, 4 * math.sqrt(1 - e * e) + 4 * math.asin(e), places=12)
        # a square well inside, an inscribed equilateral triangle, a polygon containing D, and one missing it
        a, p = disk_cap([(-0.3, -0.3), (0.3, -0.3), (0.3, 0.3), (-0.3, 0.3)])
        self.assertAlmostEqual(a, 0.36, places=13)
        self.assertAlmostEqual(p, 2.4, places=13)
        tri = [(math.cos(TWO_PI * k / 3 + 0.1), math.sin(TWO_PI * k / 3 + 0.1)) for k in range(3)]
        a, p = disk_cap([(0.999999 * x, 0.999999 * y) for x, y in tri])
        self.assertAlmostEqual(a, 0.999999 ** 2 * 3 * math.sqrt(3) / 4, places=10)
        self.assertAlmostEqual(p, 0.999999 * 3 * math.sqrt(3), places=10)
        self.assertEqual(disk_cap(list(SQUARE)), (PI, TWO_PI))
        self.assertEqual(disk_cap([(1.5, 1.5), (1.9, 1.5), (1.9, 1.9)]), (0.0, 0.0))

    def test_partition_and_monte_carlo(self):
        rng = np.random.default_rng(7)
        r = np.sqrt(rng.uniform(0.0, 1.0, 400000))
        th = rng.uniform(0.0, TWO_PI, 400000)
        x, y = r * np.cos(th), r * np.sin(th)
        worst_F, worst_A = 0.0, 0.0
        for b in all_bodies():
            F, parts = b.F()
            self.assertAlmostEqual(parts, PI, delta=1e-9, msg=b.name)
            uval, k = b.u(x, y)
            slope2 = np.array([si * si for si in b.s] + [0.0])[k]       # k = -1 picks the top (0)
            F_mc = PI * float(np.mean(1.0 / (1.0 + slope2)))
            self.assertAlmostEqual(F, F_mc, delta=0.012, msg=b.name)  # MC sd <= pi*0.5/sqrt(4e5) = 0.0025
            worst_F = max(worst_F, abs(F - F_mc))
            for t in (0.3 * b.cap, 0.7 * b.cap):
                A_mc = PI * float(np.mean(uval >= t))
                self.assertAlmostEqual(b.A(t), A_mc, delta=0.012, msg=b.name)
                worst_A = max(worst_A, abs(b.A(t) - A_mc))
        print("F0c MONTE-CARLO worst |F - F_mc| = %.5f, worst |A - A_mc| = %.5f" % (worst_F, worst_A))


class PerimeterFacts(unittest.TestCase):
    """The two facts Theorem F1 uses about the level sets, checked on non-radial bodies."""

    def test_perimeter_bounds_and_coupling(self):
        rng = np.random.default_rng(11)
        h = 1e-6
        min_cpl, min_elem, min_bog = math.inf, math.inf, math.inf
        bog_at = None
        used = skipped = 0
        cpl_poly = math.inf
        for b in all_bodies():
            for t in rng.uniform(0.02, 0.98, 20) * b.cap:
                A0, P0 = b.level(t)
                Am = b.level(t - h)[0]
                Ap = b.level(t + h)[0]
                fwd, bwd = (A0 - Ap) / h, (Am - A0) / h
                if abs(fwd - bwd) > 1e-4 * (1.0 + abs(fwd)):       # a kink of A (vertex height): skip
                    skipped += 1
                    continue
                used += 1
                w = (Am - Ap) / (2 * h)
                slack = t * w + 2 * A0 - P0
                self.assertGreaterEqual(slack, -1e-6, msg="coupling fails: %s t=%r" % (b.name, t))
                min_cpl = min(min_cpl, slack)
                if b.name.startswith("polycone"):
                    cpl_poly = min(cpl_poly, slack)
                ue = float(cb.u_elem(A0))
                ub = float(fb.u_bogosel(np.array([A0]))[0])
                self.assertLessEqual(P0, ue + 1e-12, msg="elementary U fails: %s" % b.name)
                self.assertLessEqual(P0, ub + 1e-12, msg="Bogosel U fails: %s" % b.name)
                self.assertGreaterEqual(P0, 2 * math.sqrt(PI * A0) - 1e-9)   # isoperimetric sanity
                min_elem = min(min_elem, ue - P0)
                if ub - P0 < min_bog:
                    min_bog, bog_at = ub - P0, b.name
        self.assertGreater(used, 0.8 * (used + skipped))
        print("F0c PERIMETER used=%d skipped=%d min_coupling_slack=%.6g polycone_min_slack=%.6g "
              "min_elem_slack=%.6g min_bogosel_slack=%.6g at %s" % (used, skipped, min_cpl, cpl_poly,
                                                                    min_elem, min_bog, bog_at))


class PathsAndProgramme(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bodies = all_bodies()
        cls.F = {b.name: b.F()[0] for b in cls.bodies}

    def test_path_cost_below_true_F(self):
        lines = []
        for (N, Mg) in ((20, 800), (100, 8000)):
            worst = math.inf
            worst_name = None
            for b in self.bodies:
                for kind in ("elem", "bogosel"):
                    pc = fb.path_cost(b.cap, N, Mg, U_fn(kind, Mg), b.A, True)
                    self.assertTrue(pc["monotone"], b.name)
                    self.assertEqual(pc["start_index"], Mg, b.name)
                    F = self.F[b.name]
                    self.assertLessEqual(pc["cost"], F + 1e-9,
                                         msg="%s %s N=%d: path %.9f > F %.9f" % (b.name, kind, N, pc["cost"], F))
                    if F - pc["cost"] < worst:
                        worst, worst_name = F - pc["cost"], "%s/%s" % (b.name, kind)
            lines.append("F0c PATH N=%d Mg=%d min_margin=%.6f at %s" % (N, Mg, worst, worst_name))
        print("\n".join(lines))

    def test_dp_not_above_a_body_path(self):
        N, Mg = 20, 800
        for b in self.bodies[::3]:
            for kind in ("elem", "bogosel"):
                pc = fb.path_cost(b.cap, N, Mg, U_fn(kind, Mg), b.A, True)
                r = fb.dp(b.cap, N, Mg, U_fn(kind, Mg), True)
                self.assertLessEqual(r["dp_value"], pc["cost"] + 1e-12, msg="%s %s" % (b.name, kind))

    def test_fixed_height_bound_below_bodies(self):
        N, Mg = 20, 800
        for M in (1.0, 3.0):
            bound = fb.dp(M, N, Mg, U_fn("bogosel", Mg), True)["bound_lo"]
            below = [b for b in self.bodies if b.cap <= M]
            self.assertGreaterEqual(len(below), 1)          # the polycone (height 0.84) always is
            lowest = min(self.F[b.name] for b in below)
            self.assertLessEqual(bound, lowest, msg="M=%r" % M)
            print("F0c FIXED M=%.1f bound=%.6f lowest_body_F=%.6f bodies=%d" % (M, bound, lowest, len(below)))


if __name__ == "__main__":
    unittest.main()
