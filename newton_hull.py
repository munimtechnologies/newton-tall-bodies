# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Exact resistance of convex bodies conv(disk x {0} U {P_i}) for Newton's problem.

Problem (concave convention, as in Wachsmuth 2014/2025):
    minimise  J_delta(u) = int_{unit disk} 1 / (delta + |grad u|^2) dx
    over concave u with 0 <= u <= H on the unit disk.
  * delta = 1, H = M  : Newton's classical problem for a body of height M.
  * delta = 0, H = 1  : the infinite-height limit functional J_inf of
                        Lokutsievskiy, Wachsmuth & Zelikin (Calc. Var. 2022).
    (For finite M the rescaled J_M of LWZ equals M^2 * J.)

A body is given by finitely many points P_i = (x_i, y_i, z_i), |p_i| < 1,
0 < z_i <= H, copied under the dihedral group D_k. Its upper boundary is made
of exactly three kinds of piece:
  T3  triangles spanned by three points,
  T2  triangles spanned by two points and one point b* of the unit circle,
  C   cones joining one point to an arc of the unit circle.
At a rim angle theta the cone apex is argmax_i z_i / (1 - p_i . b(theta)), so the
rim structure is the upper envelope of these functions; switches between apex i
and apex j happen where (z_j p_i - z_i p_j) . b = z_j - z_i, solved in closed form.
Triangles contribute area / (delta + |g|^2); a cone over [ta, tb] contributes
  1/2 int_ta^tb (1 - p.b)^3 / (delta (1 - p.b)^2 + z^2) dt
(composite Gauss-Legendre; exact for delta = 0, since the integrand is then a
cubic trigonometric polynomial). Every such body is admissible, so the value is
an upper bound for the true minimum. Combinatorics are found with Qhull on the
points plus a dense sample of the circle and checked by an exact area-tiling test
(pieces must cover area pi); the value itself is a smooth torch expression, so the
gradient comes from autograd.
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import minimize

try:
    import torch
    torch.set_default_dtype(torch.float64)
except ImportError:  # pragma: no cover - torch is required for optimisation only
    torch = None

TWO_PI = 2.0 * math.pi
GL_X, GL_W = np.polynomial.legendre.leggauss(20)


class StructureError(RuntimeError):
    pass


# ---------------------------------------------------------------------------
# symmetry
# ---------------------------------------------------------------------------
@dataclass
class Sym:
    k: int  # dihedral order; sector is 0 <= phi <= pi / k

    @property
    def sector(self) -> float:
        return math.pi / self.k

    def images(self, params: np.ndarray, tol: float = 1e-11):
        """Unique images of param points (rho, phi, z). Returns (xyz, p_idx, s, m)."""
        xyz, pid, ss, mm = [], [], [], []
        for i, (rho, phi, z) in enumerate(params):
            seen: list[tuple[float, float]] = []
            for m in range(self.k):
                for s in (1, -1):
                    a = s * phi + TWO_PI * m / self.k
                    x, y = rho * math.cos(a), rho * math.sin(a)
                    if any(abs(x - u) < tol and abs(y - v) < tol for u, v in seen):
                        continue
                    seen.append((x, y))
                    xyz.append((x, y, z)); pid.append(i); ss.append(s); mm.append(m)
        return (np.array(xyz, dtype=float).reshape(-1, 3), np.array(pid, dtype=int),
                np.array(ss, dtype=float), np.array(mm, dtype=float))

    def to_sector(self, x: float, y: float):
        rho = math.hypot(x, y)
        a = math.atan2(y, x) % (TWO_PI / self.k)
        if a > self.sector:
            a = TWO_PI / self.k - a
        return rho, min(max(a, 0.0), self.sector)


# ---------------------------------------------------------------------------
# combinatorial structure (numpy, no gradients)
# ---------------------------------------------------------------------------
@dataclass
class Structure:
    t3: np.ndarray            # (n3, 3) image indices
    t2: np.ndarray            # (n2, 2) image indices (i, j) of rim triangles
    t2_sign: np.ndarray       # (n2,) branch of the closed-form switch angle
    t2_off: np.ndarray        # (n2,) 2*pi offsets so angles increase around the rim
    t2_keep: np.ndarray       # (n2,) False for rim triangles of zero area (skipped)
    cone_apex: np.ndarray     # (nc,) image index of each cone
    cone_a: np.ndarray        # (nc,) index into t2 of the start switch (-1: full circle)
    cone_b: np.ndarray        # (nc,) index into t2 of the end switch, end gets +2pi if wrap
    cone_wrap: np.ndarray     # (nc,) 1.0 if the end angle needs +2pi
    node_cone: np.ndarray     # quadrature node -> cone
    node_frac: np.ndarray     # position of node within [ta, tb] as a fraction
    node_wfrac: np.ndarray    # weight / width
    area_error: float
    upper_planes: np.ndarray  # (nf, 3) z = a*x + b*y + c for discrete upper facets
    info: dict = field(default_factory=dict)


def _switch_angle(pi_, pj_, zi, zj, est):
    v = zj * pi_ - zi * pj_
    nv = math.hypot(v[0], v[1])
    if nv < 1e-15:
        raise StructureError("degenerate switch")
    c = (zj - zi) / nv
    if abs(c) > 1.0 + 1e-9:
        raise StructureError("no switch angle")
    c = max(-1.0, min(1.0, c))
    base = math.atan2(v[1], v[0])
    best = None
    for sign in (1.0, -1.0):
        raw = base + sign * math.acos(c)
        off = TWO_PI * round((est - raw) / TWO_PI)
        d = abs(raw + off - est)
        if best is None or d < best[0]:
            best = (d, sign, off, raw + off)
    return best  # (distance, sign, offset, angle)


def tri_area_grad(P):
    """P: (n,3,3) numpy. Returns signed det, area, |g|^2."""
    d1 = P[:, 1] - P[:, 0]
    d2 = P[:, 2] - P[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        gx = (d1[:, 2] * d2[:, 1] - d2[:, 2] * d1[:, 1]) / det
        gy = (d1[:, 0] * d2[:, 2] - d2[:, 0] * d1[:, 2]) / det
    return det, 0.5 * np.abs(det), gx * gx + gy * gy


def cone_area(p, ta, tb):
    x, y = p
    return 0.5 * ((tb - ta) - x * (math.sin(tb) - math.sin(ta)) + y * (math.cos(tb) - math.cos(ta)))


def build_structure(P: np.ndarray, ns: int = 4096, grid: int = 1 << 14,
                    area_tol: float = 1e-9, max_panel: float = math.pi / 24,
                    all_candidates: bool = False) -> Structure:
    N = len(P)
    if N == 0:
        raise StructureError("no points")
    if np.any(P[:, 2] <= 0) or np.any(np.hypot(P[:, 0], P[:, 1]) >= 1.0):
        raise StructureError("point outside admissible region")
    th = np.arange(ns) * TWO_PI / ns
    S = np.c_[np.cos(th), np.sin(th), np.zeros(ns)]
    X = np.vstack([P, S, [[0.0, 0.0, -1.0]]])
    try:
        hull = ConvexHull(X)
    except Exception as exc:  # QhullError
        raise StructureError(f"qhull: {exc}")
    eq = hull.equations
    up = eq[:, 2] > 1e-13
    simp = hull.simplices[up]
    eq_up = eq[up]
    if np.any(simp == N + ns):
        raise StructureError("bottom point on upper facet")
    planes = np.c_[-eq_up[:, 0] / eq_up[:, 2], -eq_up[:, 1] / eq_up[:, 2], -eq_up[:, 3] / eq_up[:, 2]]
    is_pt = simp < N
    cnt = is_pt.sum(1)
    t3 = simp[cnt == 3]
    if len(t3):
        det, area, g2 = tri_area_grad(P[t3])
        keep = np.abs(det) > 1e-14
        t3 = t3[keep]
        # exact validity: plane z = alpha + g.x must be >= 0 on the circle
        d1 = P[t3[:, 1]] - P[t3[:, 0]]
        d2 = P[t3[:, 2]] - P[t3[:, 0]]
        dt = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        gx = (d1[:, 2] * d2[:, 1] - d2[:, 2] * d1[:, 1]) / dt
        gy = (d1[:, 0] * d2[:, 2] - d2[:, 0] * d1[:, 2]) / dt
        alpha = P[t3[:, 0], 2] - gx * P[t3[:, 0], 0] - gy * P[t3[:, 0], 1]
        bad = alpha - np.hypot(gx, gy) < -1e-12
        if np.any(bad):
            raise StructureError(f"{int(bad.sum())} interior facets cross the rim")
    rim_mask = (cnt >= 1) & (cnt < 3)
    cand = np.unique(simp[rim_mask][is_pt[rim_mask]])
    if all_candidates:
        cand = np.arange(N)
    if len(cand) == 0:
        raise StructureError("no rim candidates")
    # upper envelope of s_i(theta) = z_i / (1 - p_i . b(theta))
    tg = (np.arange(grid) + 0.5) * TWO_PI / grid
    cb, sb = np.cos(tg), np.sin(tg)
    best_val = np.full(grid, -np.inf)
    best_idx = np.zeros(grid, dtype=int)
    chunk = max(1, int(4_000_000 // grid))
    for c0 in range(0, len(cand), chunk):
        cc = cand[c0:c0 + chunk]
        s = P[cc, 2][:, None] / (1.0 - P[cc, 0][:, None] * cb[None, :] - P[cc, 1][:, None] * sb[None, :])
        a = np.argmax(s, axis=0)
        v = s[a, np.arange(grid)]
        better = v > best_val
        best_val[better] = v[better]
        best_idx[better] = cc[a[better]]
    change = np.nonzero(best_idx != np.roll(best_idx, 1))[0]
    cx, cy, cz = P[cand, 0], P[cand, 1], P[cand, 2]

    def winner(t):
        s = cz / (1.0 - cx * math.cos(t) - cy * math.sin(t))
        a = int(np.argmax(s))
        return int(cand[a]), float(s[a])

    def s_of(i, t):
        return P[i, 2] / (1.0 - P[i, 0] * math.cos(t) - P[i, 1] * math.sin(t))

    def resolve(ta, ia, tb, ib, depth=0):
        """Exact switches of the envelope between angles ta (winner ia) and tb (winner ib)."""
        if ia == ib:
            return []
        mid = 0.5 * (ta + tb)
        d, sign, off, ang = _switch_angle(P[ia, :2], P[ib, :2], P[ia, 2], P[ib, 2], mid)
        span = tb - ta
        if not (ta - 1e-12 - 1e-9 * span <= ang <= tb + 1e-12 + 1e-9 * span):
            # try the other branch explicitly
            ok = False
            for sg in (1.0, -1.0):
                v = P[ib, 2] * P[ia, :2] - P[ia, 2] * P[ib, :2]
                c = max(-1.0, min(1.0, (P[ib, 2] - P[ia, 2]) / math.hypot(v[0], v[1])))
                raw = math.atan2(v[1], v[0]) + sg * math.acos(c)
                o = TWO_PI * round((mid - raw) / TWO_PI)
                if ta - 1e-9 <= raw + o <= tb + 1e-9:
                    sign, off, ang, ok = sg, o, raw + o, True
                    break
            if not ok:
                raise StructureError("switch angle outside its interval")
        m, sm = winner(ang)
        if m not in (ia, ib) and sm > s_of(ia, ang) * (1.0 + 1e-13) and depth < 60:
            return resolve(ta, ia, ang, m, depth + 1) + resolve(ang, m, tb, ib, depth + 1)
        return [(ia, ib, sign, off, ang)]

    t2, t2_sign, t2_off, t2_ang = [], [], [], []
    for g in change:
        ta = tg[g - 1] - (TWO_PI if g == 0 else 0.0)
        tb = tg[g]
        for (i, j, sign, off, ang) in resolve(ta, int(best_idx[g - 1]), tb, int(best_idx[g])):
            t2.append((i, j)); t2_sign.append(sign); t2_off.append(off); t2_ang.append(ang)
    nq = len(t2)
    cone_apex, cone_a, cone_b, cone_wrap, widths = [], [], [], [], []
    if nq == 0:
        cone_apex = [best_idx[0]]; cone_a = [-1]; cone_b = [-1]; cone_wrap = [0.0]; widths = [TWO_PI]
        ta_list, tb_list = [0.0], [TWO_PI]
    else:
        ta_list, tb_list = [], []
        for q in range(nq):
            r = (q + 1) % nq
            if t2[q][1] != t2[r][0]:
                raise StructureError("envelope inconsistency")
            ta = t2_ang[q]
            tb = t2_ang[r] + (TWO_PI if r == 0 else 0.0)
            if tb < ta - 1e-12:
                raise StructureError("non-increasing switch angles")
            cone_apex.append(t2[q][1]); cone_a.append(q); cone_b.append(r)
            cone_wrap.append(1.0 if r == 0 else 0.0); widths.append(tb - ta)
            ta_list.append(ta); tb_list.append(tb)
    # quadrature layout
    node_cone, node_frac, node_wfrac = [], [], []
    for c, w in enumerate(widths):
        npan = max(1, int(math.ceil(w / max_panel)))
        for p in range(npan):
            node_cone.extend([c] * len(GL_X))
            node_frac.extend(list((p + (GL_X + 1.0) / 2.0) / npan))
            node_wfrac.extend(list(GL_W / 2.0 / npan))
    # area tiling check
    area = 0.0
    if len(t3):
        area += float(tri_area_grad(P[t3])[1].sum())
    t2_keep = []
    for q, (i, j) in enumerate(t2):
        b = np.array([math.cos(t2_ang[q]), math.sin(t2_ang[q]), 0.0])
        det, ar, _ = tri_area_grad(np.array([[P[i], P[j], b]]))
        t2_keep.append(bool(abs(det[0]) > 1e-14))
        area += float(ar[0])
    for c in range(len(cone_apex)):
        area += cone_area(P[cone_apex[c], :2], ta_list[c], tb_list[c])
    err = area - math.pi
    if abs(err) > area_tol:
        raise StructureError(f"area tiling error {err:.3e}")
    return Structure(
        t3=np.asarray(t3, dtype=int).reshape(-1, 3), t2=np.asarray(t2, dtype=int).reshape(-1, 2),
        t2_sign=np.asarray(t2_sign, dtype=float), t2_off=np.asarray(t2_off, dtype=float),
        t2_keep=np.asarray(t2_keep, dtype=bool),
        cone_apex=np.asarray(cone_apex, dtype=int), cone_a=np.asarray(cone_a, dtype=int),
        cone_b=np.asarray(cone_b, dtype=int), cone_wrap=np.asarray(cone_wrap, dtype=float),
        node_cone=np.asarray(node_cone, dtype=int), node_frac=np.asarray(node_frac, dtype=float),
        node_wfrac=np.asarray(node_wfrac, dtype=float), area_error=err, upper_planes=planes,
        info={"n_t3": int(len(t3)), "n_t2": nq, "n_cones": len(cone_apex), "ns": ns, "grid": grid})


def robust_structure(P: np.ndarray) -> Structure:
    last = None
    for ns, grid, allc in ((4096, 1 << 14, False), (16384, 1 << 15, True), (65536, 1 << 16, True)):
        try:
            return build_structure(P, ns=ns, grid=grid, all_candidates=allc)
        except StructureError as exc:
            last = exc
    raise last


# ---------------------------------------------------------------------------
# value (torch, differentiable for fixed structure)
# ---------------------------------------------------------------------------
def _tri_term_t(A, B, C, delta):
    d1 = B - A
    d2 = C - A
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    gx = (d1[:, 2] * d2[:, 1] - d2[:, 2] * d1[:, 1]) / det
    gy = (d1[:, 0] * d2[:, 2] - d2[:, 0] * d1[:, 2]) / det
    return 0.5 * torch.abs(det) / (delta + gx * gx + gy * gy)


def value_torch(params_t, sym: Sym, pid, ss, mm, st: Structure, delta: float):
    rho, phi, z = params_t[:, 0], params_t[:, 1], params_t[:, 2]
    pid_t = torch.as_tensor(pid)
    ang = torch.as_tensor(ss) * phi[pid_t] + TWO_PI * torch.as_tensor(mm) / sym.k
    X = rho[pid_t] * torch.cos(ang)
    Y = rho[pid_t] * torch.sin(ang)
    Z = z[pid_t]
    Pt = torch.stack([X, Y, Z], dim=1)
    total = torch.zeros((), dtype=params_t.dtype)
    if len(st.t3):
        t3 = torch.as_tensor(st.t3)
        total = total + _tri_term_t(Pt[t3[:, 0]], Pt[t3[:, 1]], Pt[t3[:, 2]], delta).sum()
    if len(st.t2):
        i = torch.as_tensor(st.t2[:, 0]); j = torch.as_tensor(st.t2[:, 1])
        vx = Z[j] * X[i] - Z[i] * X[j]
        vy = Z[j] * Y[i] - Z[i] * Y[j]
        nv = torch.sqrt(vx * vx + vy * vy)
        c = torch.clamp((Z[j] - Z[i]) / nv, -1.0, 1.0)
        th = torch.atan2(vy, vx) + torch.as_tensor(st.t2_sign) * torch.acos(c) + torch.as_tensor(st.t2_off)
        Bt = torch.stack([torch.cos(th), torch.sin(th), torch.zeros_like(th)], dim=1)
        kk = torch.as_tensor(np.nonzero(st.t2_keep)[0])
        if len(kk):
            total = total + _tri_term_t(Pt[i[kk]], Pt[j[kk]], Bt[kk], delta).sum()
    else:
        th = None
    # cones
    apex = torch.as_tensor(st.cone_apex)
    if st.cone_a[0] < 0:
        ta = torch.zeros(1, dtype=params_t.dtype)
        tb = torch.full((1,), TWO_PI, dtype=params_t.dtype)
    else:
        ta = th[torch.as_tensor(st.cone_a)]
        tb = th[torch.as_tensor(st.cone_b)] + TWO_PI * torch.as_tensor(st.cone_wrap)
    width = tb - ta
    nc = torch.as_tensor(st.node_cone)
    t = ta[nc] + width[nc] * torch.as_tensor(st.node_frac)
    w = width[nc] * torch.as_tensor(st.node_wfrac)
    a = apex[nc]
    one_m = 1.0 - X[a] * torch.cos(t) - Y[a] * torch.sin(t)
    f = 0.5 * one_m ** 3 / (delta * one_m ** 2 + Z[a] ** 2)
    total = total + (w * f).sum()
    return total


# ---------------------------------------------------------------------------
# problem wrapper
# ---------------------------------------------------------------------------
class Problem:
    def __init__(self, k: int, delta: float, H: float):
        self.sym = Sym(k)
        self.delta = float(delta)
        self.H = float(H)
        self.n_eval = 0
        self.n_fail = 0

    def evaluate(self, params: np.ndarray, grad: bool = True):
        params = np.asarray(params, dtype=float).reshape(-1, 3)
        P, pid, ss, mm = self.sym.images(params)
        st = robust_structure(P)
        if torch is None:
            raise RuntimeError("torch is required")
        pt = torch.tensor(params, requires_grad=grad)
        val = value_torch(pt, self.sym, pid, ss, mm, st, self.delta)
        if grad:
            val.backward()
            return float(val.item()), pt.grad.numpy().ravel().copy(), st
        return float(val.item()), None, st

    def value(self, params) -> float:
        return self.evaluate(params, grad=False)[0]

    def bounds(self, n: int, rmax: float = 0.9995, zmin_frac: float = 1e-6):
        b = []
        for _ in range(n):
            b += [(0.0, rmax), (0.0, self.sym.sector), (zmin_frac * self.H, self.H)]
        return b

    def optimise(self, params: np.ndarray, maxiter: int = 3000, time_limit: float = 900.0):
        params = np.asarray(params, dtype=float).reshape(-1, 3)
        start = time.time()
        state = {"best": None, "best_x": None}

        class _Stop(Exception):
            pass

        def fun(x):
            self.n_eval += 1
            try:
                v, g, _ = self.evaluate(x)
            except (StructureError, ValueError, FloatingPointError, ZeroDivisionError, RuntimeError,
                    IndexError):
                self.n_fail += 1
                return 1e6, np.zeros_like(x)
            if not np.isfinite(v) or not np.all(np.isfinite(g)):
                self.n_fail += 1
                return 1e6, np.zeros_like(x)
            if state["best"] is None or v < state["best"]:
                state["best"], state["best_x"] = v, x.copy()
            if time.time() - start > time_limit:
                raise _Stop()
            return v, g

        try:
            minimize(fun, params.ravel(), jac=True, method="L-BFGS-B", bounds=self.bounds(len(params)),
                     options={"maxiter": maxiter, "maxfun": maxiter * 3, "ftol": 1e-16, "gtol": 1e-13,
                              "maxcor": 30})
        except _Stop:
            pass
        if state["best_x"] is None:
            return params, self.value(params)
        return state["best_x"].reshape(-1, 3), state["best"]

    # ---- point management -------------------------------------------------
    def active(self, params: np.ndarray) -> np.ndarray:
        P, pid, ss, mm = self.sym.images(params)
        st = robust_structure(P)
        used = set(st.t3.ravel().tolist()) | set(st.t2.ravel().tolist()) | set(st.cone_apex.tolist())
        keep = sorted({int(pid[u]) for u in used})
        return np.asarray(params)[keep]

    def height(self, params: np.ndarray, xy: np.ndarray) -> np.ndarray:
        P, *_ = self.sym.images(params)
        st = robust_structure(P)
        pl = st.upper_planes
        zz = pl[:, 0][None, :] * xy[:, 0][:, None] + pl[:, 1][None, :] * xy[:, 1][:, None] + pl[:, 2][None, :]
        return np.maximum(zz.min(axis=1), 0.0)

    def refine(self, params: np.ndarray, eps: float, max_new: int = 400, rng=None) -> np.ndarray:
        """Add points slightly above the current boundary (Wachsmuth-style refinement)."""
        params = self.active(params)
        P, pid, ss, mm = self.sym.images(params)
        st = robust_structure(P)
        cand = []
        for tri in st.t3:
            cand.append(P[tri, :2].mean(0))
        if len(st.t2):
            for q, (i, j) in enumerate(st.t2):
                vx, vy = (P[j, 2] * P[i, :2] - P[i, 2] * P[j, :2])
                c = (P[j, 2] - P[i, 2]) / math.hypot(vx, vy)
                th = math.atan2(vy, vx) + st.t2_sign[q] * math.acos(max(-1, min(1, c))) + st.t2_off[q]
                b = np.array([math.cos(th), math.sin(th)])
                cand.append((P[i, :2] + P[j, :2] + b) / 3.0)
                # midpoint of the rim-facing edges, pulled slightly inside
                cand.append(0.5 * (P[i, :2] + b) * 0.995)
        for c_idx, a in enumerate(st.cone_apex):
            # middle of the cone region (half-way to the rim at mid-angle)
            if st.cone_a[0] < 0:
                ths = [0.0, math.pi / 2, math.pi, 1.5 * math.pi]
            else:
                q, r = st.cone_a[c_idx], st.cone_b[c_idx]
                tha = _t2_angle(P, st, q)
                thb = _t2_angle(P, st, r) + TWO_PI * st.cone_wrap[c_idx]
                ths = [0.5 * (tha + thb)]
            for t in ths:
                b = np.array([math.cos(t), math.sin(t)])
                cand.append(P[a, :2] + 0.5 * (b - P[a, :2]))
        if not cand:
            return params
        cand = np.array(cand)
        sec = np.array([self.sym.to_sector(x, y) for x, y in cand])
        # drop near-duplicates of each other and of existing points
        existing = [(r * math.cos(p), r * math.sin(p)) for r, p, _ in params]
        chosen = []
        for r, p in sec:
            if r >= 0.999:
                continue
            x, y = r * math.cos(p), r * math.sin(p)
            if any((x - u) ** 2 + (y - v) ** 2 < 1e-8 for u, v in existing):
                continue
            existing.append((x, y)); chosen.append((r, p))
        if not chosen:
            return params
        chosen = np.array(chosen)
        if len(chosen) > max_new:
            rng = rng or np.random.default_rng(0)
            chosen = chosen[rng.choice(len(chosen), max_new, replace=False)]
        xy = np.c_[chosen[:, 0] * np.cos(chosen[:, 1]), chosen[:, 0] * np.sin(chosen[:, 1])]
        z = self.height(params, xy) + eps * self.H
        if self.delta > 0:
            # a flat front is allowed (it costs area / delta): clip to the height bound
            z = np.minimum(z, self.H)
            keep = np.ones(len(z), dtype=bool)
        else:
            # J_inf: flat faces cost infinity, so never add points that would sit on the top
            keep = z < self.H * (1.0 - 10.0 * eps)
        if not np.any(keep):
            return params
        new = np.c_[chosen[keep], z[keep]]
        return np.vstack([params, new])


def _t2_angle(P, st, q):
    i, j = st.t2[q]
    vx, vy = (P[j, 2] * P[i, :2] - P[i, 2] * P[j, :2])
    c = (P[j, 2] - P[i, 2]) / math.hypot(vx, vy)
    return math.atan2(vy, vx) + st.t2_sign[q] * math.acos(max(-1, min(1, c))) + st.t2_off[q]


# ---------------------------------------------------------------------------
# independent check: polyhedral hull with N rim samples (no envelope, no cones)
# ---------------------------------------------------------------------------
def discrete_value(P: np.ndarray, delta: float, ns: int) -> float:
    """Resistance of conv(points U regular ns-gon at z=0), integrated over the polygon.
    Converges to the exact value as O(ns^-2); used only as an independent check."""
    th = np.arange(ns) * TWO_PI / ns
    S = np.c_[np.cos(th), np.sin(th), np.zeros(ns)]
    X = np.vstack([P, S, [[0.0, 0.0, -1.0]]])
    hull = ConvexHull(X)
    eq = hull.equations
    up = eq[:, 2] > 1e-13
    simp = hull.simplices[up]
    det, area, _ = tri_area_grad(X[simp])
    nx, ny, nz = eq[up, 0], eq[up, 1], eq[up, 2]
    g2 = (nx * nx + ny * ny) / (nz * nz)
    ok = area > 0
    return float(np.sum(area[ok] / (delta + g2[ok])))


def richardson_check(P: np.ndarray, delta: float, levels=(1 << 13, 1 << 14, 1 << 15)) -> dict:
    vals = [discrete_value(P, delta, n) for n in levels]
    extrap = [(4 * vals[i + 1] - vals[i]) / 3 for i in range(len(vals) - 1)]
    return {"ns": list(levels), "values": vals, "richardson": extrap}
