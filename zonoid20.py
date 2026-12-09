#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 20a: zonoid-schedule bodies for Newton's problem at infinite height.

Pre-registered in PREREG-ARM20A.md; derivation in NOTE-ARM20-ZONOID.md.

A body of height 1 over the unit disk D is given by its level sets
    S_t = (1 - p(t)) D + sum_i b_i(t) [-e_i, e_i],   e_i = (cos phi_i, sin phi_i),  phi_i = i pi / M,
with support function h(theta, t) = 1 - p(t) + sum_i b_i(t) |cos(theta - phi_i)|.
Schedules are piecewise linear on a mesh graded towards the top. With v = -h_t:
    J = int_0^1 [ (1 - p) int_0^{2 pi} v^3 dtheta + sum_i 4 b_i v(phi_i + pi/2)^3 ] dt.
The body is admissible iff 1 - p >= 0, b_i >= 0, v >= 0 at t = 0+, v nondecreasing in t for every theta,
p(1) = 1 and b_i(1) = 0 for i >= 1 (the top is the segment b_0(1) [-e_0, e_0]). All of these are linear in
the slopes, and J is a quartic polynomial in them. Every admissible schedule is a real convex body, so
every value of J printed for an admissible schedule is a true upper bound for the infimum.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

PI = math.pi
L_HULL = (3 * PI - math.sqrt(9 * PI * PI - 64)) / 8      # 0.555271...
RADIAL = 27 * PI / 32
RECORD = 2.13980345235297630                             # certified record (GRADE-RUN8.md)


def hull_parts(l):
    """(T1, T2, J) of the segment hull B_l."""
    t1 = PI - 4 * l + (8.0 / 3.0) * l ** 3 - (3 * PI / 8) * l ** 4
    t2 = (3 * PI / 2) * l ** 2 - 4 * l ** 3 + (3 * PI / 8) * l ** 4
    return t1, t2, t1 + t2


J_HULL_MIN = hull_parts(L_HULL)[2]                       # 2.1451875869...


def mesh(N, gamma=2.0):
    """N + 1 nodes on [0, 1], graded towards t = 1 (nested under N -> 2N)."""
    e = 1.0 - (1.0 - np.arange(N + 1) / float(N)) ** gamma
    e[0] = 0.0
    e[-1] = 1.0
    return e


class Family:
    """M segment directions phi_i = i pi / M. With symmetric=True the directions i and M - i share one
    schedule (bodies symmetric under both coordinate reflections)."""

    def __init__(self, M, symmetric=True, panels_per_pi=8, gl=10):
        if M < 1:
            raise ValueError("M >= 1")
        self.M = M
        self.symmetric = bool(symmetric)
        self.phi = PI * np.arange(M) / float(M)
        if symmetric:
            self.cmap = np.array([min(i, M - i) for i in range(M)], dtype=int)
        else:
            self.cmap = np.arange(M, dtype=int)
        self.C = int(self.cmap.max()) + 1
        self.mult = np.bincount(self.cmap, minlength=self.C).astype(float)
        self.rep = np.array([int(np.where(self.cmap == c)[0][0]) for c in range(self.C)], dtype=int)
        kinks = np.unique(np.round(np.mod(self.phi + PI / 2, PI), 14))
        brk = np.unique(np.concatenate([[0.0, PI], kinks]))
        gx, gw = np.polynomial.legendre.leggauss(gl)
        th, w = [], []
        for a, b in zip(brk[:-1], brk[1:]):
            if b - a < 1e-13:
                continue
            npan = max(1, int(math.ceil((b - a) / (PI / panels_per_pi) - 1e-9)))
            for k in range(npan):
                lo = a + (b - a) * k / npan
                hi = a + (b - a) * (k + 1) / npan
                th.append(0.5 * (hi - lo) * gx + 0.5 * (hi + lo))
                w.append(0.5 * (hi - lo) * gw)
        self.th = np.concatenate(th)
        self.w2 = 2.0 * np.concatenate(w)                 # weights for the full circle (period pi)
        self.Phi = self.vmat(self.th)                     # v(theta_q) = Phi @ slopes
        self.Dm = self.dmat(self.th)                      # h_theta(theta_q) = Dm @ b
        self.Psi = self.vmat(self.phi[self.rep] + PI / 2)  # v at the normals of the segment sides

    # ---- angular matrices (columns: classes)
    def absmat(self, theta):
        theta = np.atleast_1d(np.asarray(theta, float))
        a = np.abs(np.cos(theta[:, None] - self.phi[None, :]))
        out = np.zeros((len(theta), self.C))
        for i in range(self.M):
            out[:, self.cmap[i]] += a[:, i]
        return out

    def vmat(self, theta):
        am = self.absmat(theta)
        return np.hstack([np.ones((am.shape[0], 1)), -am])

    def dmat(self, theta):
        theta = np.atleast_1d(np.asarray(theta, float))
        d = theta[:, None] - self.phi[None, :]
        a = -np.sign(np.cos(d)) * np.sin(d)
        out = np.zeros((len(theta), self.C))
        for i in range(self.M):
            out[:, self.cmap[i]] += a[:, i]
        return out

    # ---- the functional
    def _state(self, Y, e):
        dt = np.diff(e)
        end = np.cumsum(Y * dt[None, :], axis=1)
        mid = end - 0.5 * Y * dt[None, :]
        return dt, end, mid

    def J_grad(self, Y, e):
        """J and its gradient with respect to the slopes Y (shape (C + 1, N))."""
        dt, end, mid = self._state(Y, e)
        Vq = self.Phi @ Y
        I = self.w2 @ Vq ** 3
        Vm = self.Psi @ Y
        mass = 4.0 * np.sum(self.mult[:, None] * mid[1:] * Vm ** 3, axis=0)
        J = float(np.sum(dt * ((1.0 - mid[0]) * I + mass)))
        g = (self.Phi.T @ (self.w2[:, None] * 3.0 * Vq ** 2)) * (dt * (1.0 - mid[0]))[None, :]
        g = g + self.Psi.T @ (12.0 * self.mult[:, None] * mid[1:] * Vm ** 2 * dt[None, :])
        WI = dt * I
        suf = np.cumsum(WI[::-1])[::-1] - WI
        g[0] -= dt * (0.5 * WI + suf)
        WV = 4.0 * self.mult[:, None] * Vm ** 3 * dt[None, :]
        sufV = np.cumsum(WV[:, ::-1], axis=1)[:, ::-1] - WV
        g[1:] += dt[None, :] * (0.5 * WV + sufV)
        return J, g

    def J(self, Y, e):
        return self.J_grad(Y, e)[0]

    def split(self, Y, e):
        """(T1, T2) by a route without point masses: T1 = iint h v^3, T2 = 3 iint v^2 h_theta h_theta_t."""
        dt, end, mid = self._state(Y, e)
        Vq = self.Phi @ Y
        h = 1.0 - self.Phi @ mid
        hth = self.Dm @ mid[1:]
        htht = self.Dm @ Y[1:]
        T1 = float(np.sum(dt * (self.w2 @ (h * Vq ** 3))))
        T2 = float(np.sum(dt * (self.w2 @ (3.0 * Vq ** 2 * hth * htht))))
        return T1, T2

    # ---- admissibility
    def min_over_theta(self, coef):
        """Exact minimum over theta of coef[0] - sum_c coef[1 + c] * (class function c)."""
        a = float(coef[0])
        ci = np.asarray(coef[1:], float)[self.cmap]
        kinks = np.sort(np.mod(self.phi + PI / 2, PI))
        edges = np.concatenate([kinks, [kinks[0] + PI]])
        best = -np.inf
        for lo, hi in zip(edges[:-1], edges[1:]):
            if hi - lo < 1e-13:
                continue
            s = np.sign(np.cos(0.5 * (lo + hi) - self.phi))
            P = float(np.sum(ci * s * np.cos(self.phi)))
            Q = float(np.sum(ci * s * np.sin(self.phi)))
            m = max(P * math.cos(lo) + Q * math.sin(lo), P * math.cos(hi) + Q * math.sin(hi))
            R = math.hypot(P, Q)
            if R > 0.0:
                psi = math.atan2(Q, P)
                if math.fmod(math.fmod(psi - lo, 2 * PI) + 2 * PI, 2 * PI) < hi - lo:
                    m = R
            best = max(best, m)
        return a - best

    def admissibility(self, Y, e, top_classes_zero=True):
        """Smallest slack of the exact admissibility conditions (>= 0 means admissible)."""
        dt, end, mid = self._state(Y, e)
        N = Y.shape[1]
        slack = self.min_over_theta(Y[:, 0])
        for n in range(N - 1):
            slack = min(slack, self.min_over_theta(Y[:, n + 1] - Y[:, n]))
        slack = min(slack, float(np.min(end[1:])))
        slack = min(slack, float(np.min(1.0 - end[0])))
        slack = min(slack, -abs(float(end[0, -1]) - 1.0))
        if top_classes_zero and self.C > 1:
            slack = min(slack, -float(np.max(np.abs(end[2:, -1]))) if self.C > 1 else 0.0)
        return float(slack)

    def angle_grid(self):
        """Angles at which 'v >= 0' and 'v nondecreasing' are imposed, and the factor kappa. The grid
        contains every kink and, for symmetric families, the symmetry angles 0 and pi/2. For M = 1 with
        symmetry the two angles 0 and pi/2 are exact (c |cos theta| is extreme only there): kappa = 1."""
        if self.M == 1 and self.symmetric:
            return np.array([0.0, PI / 2]), 1.0
        MG = self.M * max(2, int(math.ceil(16.0 / self.M)))
        delta = PI / (2.0 * MG)
        nang = MG + 1 if self.symmetric else 2 * MG
        return delta * np.arange(nang), math.cos(delta / 2.0)

    def constraints(self, e, l_fix=None, fix_A=False):
        """Linear constraints on y = Y.ravel(): Gm @ y + cvec >= 0 and E @ y = rhs. The rows for
        'v >= 0' and 'v nondecreasing' are imposed on an angular grid that contains every kink; a
        second copy scaled by 1 / cos(delta / 2) makes them hold for every theta (NOTE-ARM20 s3)."""
        N = len(e) - 1
        dt = np.diff(e)
        nv = (self.C + 1) * N
        ang, kappa = self.angle_grid()
        nang = len(ang)
        facs = (1.0,) if kappa == 1.0 else (1.0, 1.0 / kappa)
        Am = self.absmat(ang)
        rows, cst = [], []
        for j in range(nang):
            for fac in facs:
                r = np.zeros(nv)
                r[0] = 1.0
                for c in range(self.C):
                    r[(1 + c) * N] = -fac * Am[j, c]
                rows.append(r)
                cst.append(0.0)
        for n in range(N - 1):
            for j in range(nang):
                for fac in facs:
                    r = np.zeros(nv)
                    r[n + 1] = 1.0
                    r[n] = -1.0
                    for c in range(self.C):
                        r[(1 + c) * N + n + 1] = -fac * Am[j, c]
                        r[(1 + c) * N + n] = fac * Am[j, c]
                    rows.append(r)
                    cst.append(0.0)
        for c in range(self.C):
            last = N if c == 0 else N - 1                 # b_c(1) = 0 is an equality for c >= 1
            for n in range(last):
                r = np.zeros(nv)
                r[(1 + c) * N: (1 + c) * N + n + 1] = dt[: n + 1]
                rows.append(r)
                cst.append(0.0)
        for n in range(N - 1):
            r = np.zeros(nv)
            r[: n + 1] = -dt[: n + 1]
            rows.append(r)
            cst.append(1.0)
        eq, rhs = [], []
        if fix_A:
            for n in range(N):
                r = np.zeros(nv)
                r[n] = 1.0
                eq.append(r)
                rhs.append(1.0)
        else:
            r = np.zeros(nv)
            r[:N] = dt
            eq.append(r)
            rhs.append(1.0)
        for c in range(self.C):
            if c == 0 and l_fix is None:
                continue
            r = np.zeros(nv)
            r[(1 + c) * N: (2 + c) * N] = dt
            eq.append(r)
            rhs.append(float(l_fix) if c == 0 else 0.0)
        return np.array(rows), np.array(cst), np.array(eq), np.array(rhs)

    # ---- helpers
    def embed_from(self, other, Y):
        """Slopes of the same body in this family, which must contain the directions of `other`
        (self.M = 2 * other.M, both symmetric)."""
        if not (self.symmetric and other.symmetric and self.M == 2 * other.M):
            raise ValueError("embedding needs symmetric families with M doubled")
        out = np.zeros((self.C + 1, Y.shape[1]))
        out[0] = Y[0]
        for c in range(other.C):
            out[1 + 2 * c] = Y[1 + c]
        return out

    def accel(self, Y, theta):
        r = self.vmat([theta])[0]
        v0 = float(r @ Y[:, 0])
        v1 = float(r @ Y[:, -1])
        return (v1 / v0) if v0 > 1e-12 else None


def refine(Y):
    """Slopes of the same body on the mesh with twice as many steps."""
    return np.repeat(Y, 2, axis=1)


def slopes_from_profiles(e, p_fun, b_funs):
    dt = np.diff(e)
    rows = [np.diff(p_fun(e)) / dt]
    for f in b_funs:
        rows.append(np.diff(f(e)) / dt)
    return np.array(rows)


def start_bodies(fam, e, l0, rng, n_random):
    """Admissible starting schedules (admissible by construction; see NOTE-ARM20 s4)."""
    zero = lambda t: 0.0 * t
    lin = lambda t: t
    out = []
    out.append(("hull", slopes_from_profiles(e, lin, [lambda t: l0 * t] + [zero] * (fam.C - 1))))
    c = min(1.8, 0.9 / l0)
    out.append(("eshape", slopes_from_profiles(
        e, lin, [lambda t: l0 * (c * t - (c - 1) * t * t)] + [zero] * (fam.C - 1))))
    out.append(("warp", slopes_from_profiles(
        e, lambda t: t ** 1.2, [lambda t: l0 * t ** 1.2] + [zero] * (fam.C - 1))))
    for k in range(n_random):
        cc = 1.0 + rng.random() * (min(2.0, 0.9 / l0) - 1.0)
        funs = [lambda t, cc=cc: l0 * (cc * t - (cc - 1) * t * t)]
        if fam.C > 1:
            raw = rng.random(fam.C - 1)
            room = (0.95 - l0 * cc) * (0.2 + 0.8 * rng.random())
            a = raw * room / (4.0 * float(np.sum(fam.mult[1:] * raw)))
            for j in range(fam.C - 1):
                funs.append(lambda t, aj=a[j]: 4.0 * aj * t * (1.0 - t))
        out.append(("random%d" % k, slopes_from_profiles(e, lin, funs)))
    return out


def kkt_residual(g, Gm, cvec, E, y):
    """Relative distance of the gradient from the cone of active constraint normals (0 = KKT point)."""
    try:
        from scipy.optimize import nnls
        act = (Gm @ y + cvec) <= 1e-7
        A = np.hstack([Gm[act].T, E.T, -E.T])
        _, rn = nnls(A, g, maxiter=30 * A.shape[1])
        return float(rn / max(1.0, float(np.linalg.norm(g))))
    except Exception as exc:  # reported, never hidden
        return "error: %r" % (exc,)


def optimise(fam, e, starts, l_fix=None, fix_A=False, maxiter=500, label="", fallback=True):
    from scipy.optimize import minimize
    N = len(e) - 1
    shp = (fam.C + 1, N)
    Gm, cvec, E, rhs = fam.constraints(e, l_fix=l_fix, fix_A=fix_A)
    cons = [{"type": "ineq", "fun": lambda y: Gm @ y + cvec, "jac": lambda y: Gm},
            {"type": "eq", "fun": lambda y: E @ y - rhs, "jac": lambda y: E}]

    def fg(y):
        J, g = fam.J_grad(y.reshape(shp), e)
        return J, g.ravel()

    best = None
    runs = []
    for name, Y0 in starts:
        t0 = time.time()
        y0 = np.asarray(Y0, float).ravel()
        J0 = fam.J(Y0, e)
        cand = [(J0, y0, "start")]
        rec = {"start": name, "J_start": J0, "start_slack": fam.admissibility(Y0, e)}
        try:
            res = minimize(fg, y0, jac=True, method="SLSQP", constraints=cons,
                           options={"maxiter": maxiter, "ftol": 1e-12})
            y = np.asarray(res.x, float)
            Jr = fam.J(y.reshape(shp), e)
            slack = fam.admissibility(y.reshape(shp), e)
            rec.update({"J": Jr, "slack": slack, "status": int(res.status), "nit": int(res.nit),
                        "message": str(res.message)})
            if slack >= -1e-8 and math.isfinite(Jr):
                cand.append((Jr, y, "slsqp"))
        except Exception as exc:  # reported, never hidden
            rec["error"] = repr(exc)
        need_fallback = ("J" not in rec or rec["slack"] < -1e-8 or rec["status"] not in (0, 8, 9))
        if need_fallback and fallback and name != "embedded":
            try:   # second method for degenerate cases; its output passes the same exact check
                from scipy.optimize import LinearConstraint
                res2 = minimize(fg, y0, jac=True, method="trust-constr",
                                constraints=[LinearConstraint(Gm, -cvec, np.inf), LinearConstraint(E, rhs, rhs)],
                                options={"maxiter": 300, "gtol": 1e-9, "xtol": 1e-12})
                y2 = np.asarray(res2.x, float)
                J2 = fam.J(y2.reshape(shp), e)
                slack2 = fam.admissibility(y2.reshape(shp), e)
                rec.update({"J_fallback": J2, "slack_fallback": slack2, "status_fallback": int(res2.status)})
                if slack2 >= -1e-8 and math.isfinite(J2):
                    cand.append((J2, y2, "trust-constr"))
            except Exception as exc:  # reported, never hidden
                rec["error_fallback"] = repr(exc)
        rec["seconds"] = time.time() - t0
        runs.append(rec)
        print("RUN %s start=%s J_start=%.9f J=%s slack=%s nit=%s seconds=%.1f"
              % (label, name, J0, rec.get("J"), rec.get("slack"), rec.get("nit"), rec["seconds"]), flush=True)
        for Jc, yc, how in cand:
            if fam.admissibility(yc.reshape(shp), e) >= -1e-8 and (best is None or Jc < best["J"]):
                best = {"J": Jc, "y": yc.copy(), "start": name, "how": how}
    if best is not None:
        Y = best["y"].reshape(shp)
        T1, T2 = fam.split(Y, e)
        g = fam.J_grad(Y, e)[1].ravel()
        dt = np.diff(e)
        best.update({
            "Y": Y, "T1": T1, "T2": T2, "split_error": abs(T1 + T2 - best["J"]),
            "slack": fam.admissibility(Y, e), "l": float(np.sum(Y[1] * dt)),
            "accel_0": fam.accel(Y, 0.0), "accel_45": fam.accel(Y, PI / 4), "accel_90": fam.accel(Y, PI / 2),
            "kkt_residual": kkt_residual(g, Gm, cvec, E, best["y"]),
            "n_constraints": int(Gm.shape[0]), "n_variables": int(Gm.shape[1])})
    return best, runs


def radial_control(N):
    """Minimum of J over radial bodies with piecewise-linear convex p on the graded mesh. The
    continuous minimum is 27 pi / 32 (p = 1 - (1 - t)^(3/4)); every schedule gives a value above it."""
    from scipy.optimize import minimize
    e = mesh(N)
    dt = np.diff(e)

    def fg(A):
        end = np.cumsum(A * dt)
        mid = end - 0.5 * A * dt
        J = float(np.sum(dt * (1.0 - mid) * 2 * PI * A ** 3))
        W = dt * 2 * PI * A ** 3
        suf = np.cumsum(W[::-1])[::-1] - W
        g = dt * (1.0 - mid) * 6 * PI * A ** 2 - dt * (0.5 * W + suf)
        return J, g

    D = np.zeros((N, N))
    D[0, 0] = 1.0
    for n in range(N - 1):
        D[n + 1, n + 1] = 1.0
        D[n + 1, n] = -1.0
    cons = [{"type": "ineq", "fun": lambda A: D @ A, "jac": lambda A: D},
            {"type": "eq", "fun": lambda A: np.array([np.dot(A, dt) - 1.0]), "jac": lambda A: dt[None, :]}]
    A0 = np.diff(e ** 1.3) / dt                           # strictly convex start, p = t^1.3
    res = minimize(fg, A0, jac=True, method="SLSQP", constraints=cons,
                   options={"maxiter": 2000, "ftol": 1e-13})
    A = np.asarray(res.x, float)
    ok = bool(np.all(D @ A >= -1e-9) and abs(np.dot(A, dt) - 1.0) <= 1e-9)
    return fg(A)[0], ok, A


def body_record(fam, e, best):
    if best is None:
        return None
    out = {k: best[k] for k in ("J", "T1", "T2", "split_error", "slack", "l", "accel_0", "accel_45",
                                "accel_90", "kkt_residual", "start", "how", "n_constraints", "n_variables")}
    out["M"] = fam.M
    out["N"] = len(e) - 1
    out["mesh"] = e.tolist()
    out["slopes"] = best["Y"].tolist()
    out["below_hull_by"] = J_HULL_MIN - best["J"]
    out["above_record_by"] = best["J"] - RECORD
    return out


def closed_M2(A, B, Cc, e):
    """Closed form for M = 2 (disk + rectangle): slopes A (p), B (segment on the x axis), Cc (segment on
    the y axis)."""
    dt = np.diff(e)
    p = np.cumsum(A * dt) - 0.5 * A * dt
    b = np.cumsum(B * dt) - 0.5 * B * dt
    c = np.cumsum(Cc * dt) - 0.5 * Cc * dt
    F3 = (2 * PI * A ** 3 - 12 * A ** 2 * (B + Cc) + 3 * PI * A * (B ** 2 + Cc ** 2) + 12 * A * B * Cc
          - (8.0 / 3.0) * (B ** 3 + Cc ** 3) - 4 * (B ** 2 * Cc + B * Cc ** 2))
    return float(np.sum(dt * ((1 - p) * F3 + 4 * b * (A - Cc) ** 3 + 4 * c * (A - B) ** 3)))


def run(out_dir, budget_minutes=170.0, N=40, seed=20):
    t_start = time.time()
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    R = {"arm": "20a", "N": N, "gates": {}, "measure": {}, "pred": {}, "J_hull_min": J_HULL_MIN,
         "record": RECORD}
    gates = R["gates"]

    def save():
        R["seconds"] = time.time() - t_start
        with open(os.path.join(out_dir, "arm20a_results.json"), "w") as f:
            json.dump(R, f, indent=1)

    e = mesh(N)
    dt = np.diff(e)

    # G1: the evaluator is exact on known bodies and two independent routes agree
    g1 = {}
    ok1 = True
    for M, sym, cls in ((1, True, 0), (4, True, 0), (4, False, 1), (3, False, 2), (8, True, 0)):
        fam = Family(M, symmetric=sym)
        for l in (0.3, L_HULL, 0.8):
            Y = np.zeros((fam.C + 1, N))
            Y[0] = 1.0
            Y[1 + cls] = l
            J = fam.J(Y, e)
            T1, T2 = fam.split(Y, e)
            good = (abs(J - hull_parts(l)[2]) < 1e-11 and abs(T1 - hull_parts(l)[0]) < 1e-11
                    and abs(T2 - hull_parts(l)[1]) < 1e-11)
            g1["hull_M%d_sym%d_class%d_l%.4f" % (M, sym, cls, l)] = {"J": J, "exact": hull_parts(l)[2],
                                                                     "pass": bool(good)}
            ok1 &= bool(good)
    fam2 = Family(2)
    for k in range(3):
        A = 0.8 + 0.4 * rng.random(N)
        B = 0.5 * rng.random(N) - 0.1
        Cc = 0.4 * rng.random(N) - 0.2
        J = fam2.J(np.array([A, B, Cc]), e)
        Jc = closed_M2(A, B, Cc, e)
        good = abs(J - Jc) < 1e-11 * max(1.0, abs(Jc))
        g1["closed_M2_%d" % k] = {"J": J, "closed": Jc, "pass": bool(good)}
        ok1 &= bool(good)
    for M, sym in ((2, True), (4, True), (8, True), (16, True), (3, False), (5, False)):
        fam = Family(M, symmetric=sym)
        Y = np.vstack([0.8 + 0.4 * rng.random((1, N)), 0.3 * rng.random((fam.C, N)) - 0.1])
        J = fam.J(Y, e)
        T1, T2 = fam.split(Y, e)
        good = abs(J - T1 - T2) < 1e-10 * max(1.0, abs(J))
        g1["split_M%d_sym%d" % (M, sym)] = {"J": J, "T1_plus_T2": T1 + T2, "pass": bool(good)}
        ok1 &= bool(good)
    fam4, fam8 = Family(4), Family(8)
    Y4 = np.vstack([0.8 + 0.4 * rng.random((1, N)), 0.2 * rng.random((fam4.C, N))])
    Ja, Jb = fam4.J(Y4, e), fam8.J(fam8.embed_from(fam4, Y4), e)
    Jc = fam4.J(refine(Y4), mesh(2 * N))
    good = abs(Ja - Jb) < 1e-11 * abs(Ja) and abs(Ja - Jc) < 1e-11 * abs(Ja)
    g1["embed_and_refine"] = {"J": Ja, "embedded": Jb, "refined": Jc, "pass": bool(good)}
    ok1 &= bool(good)
    gates["G1_evaluator"] = {"pass": bool(ok1), "cases": g1}

    # G2: gradient against central differences
    worst = 0.0
    for M in (1, 2, 8):
        fam = Family(M)
        Y = np.vstack([0.9 + 0.2 * rng.random((1, N)), 0.2 * rng.random((fam.C, N))])
        g = fam.J_grad(Y, e)[1].ravel()
        y = Y.ravel()
        for i in rng.choice(len(y), size=min(60, len(y)), replace=False):
            d = np.zeros(len(y))
            d[i] = 1e-6
            fd = (fam.J((y + d).reshape(Y.shape), e) - fam.J((y - d).reshape(Y.shape), e)) / 2e-6
            worst = max(worst, abs(fd - g[i]))
    gates["G2_gradient"] = {"pass": bool(worst < 1e-6), "worst_abs_error": worst}

    # G3: exact minimum over theta, and the conservative rows imply the exact condition
    ok3 = True
    worst_gap = 0.0
    worst_cons = 0.0
    for M, sym in ((1, True), (2, True), (4, True), (8, True), (3, False)):
        fam = Family(M, symmetric=sym)
        ang, kappa = fam.angle_grid()
        Am = fam.absmat(ang)
        fine = fam.absmat(np.linspace(0.0, PI, 20161))     # 20160 steps: every kink is a grid point
        for k in range(40):
            c = rng.normal(size=fam.C)
            exact = fam.min_over_theta(np.r_[0.0, c])
            brute = float(np.min(-(fine @ c)))
            worst_gap = max(worst_gap, abs(exact - brute))
            ok3 &= bool(exact <= brute + 1e-12 and abs(exact - brute) < 1e-6)
            m = Am @ c
            a_star = float(np.max(np.maximum(m, m / kappa)))
            cons_slack = fam.min_over_theta(np.r_[a_star, c])
            worst_cons = min(worst_cons, cons_slack)
            ok3 &= bool(cons_slack >= -1e-12)
    gates["G3_theta_minimum"] = {"pass": bool(ok3), "worst_exact_vs_brute": worst_gap,
                                 "worst_conservative_slack": worst_cons}

    # G4: radial control (rigorous sandwich: every schedule is above 27 pi / 32)
    J20, ok20, _ = radial_control(N // 2)
    J40, ok40, _ = radial_control(N)
    ok4 = bool(ok20 and ok40 and J40 >= RADIAL - 1e-9 and J40 - RADIAL <= 3e-3 and J40 < J20)
    fam1 = Family(1)
    Ar = 0.5 + rng.random(N)
    Jr = fam1.J(np.array([Ar, np.zeros(N)]), e)
    Jr2 = float(np.sum(dt * (1.0 - (np.cumsum(Ar * dt) - 0.5 * Ar * dt)) * 2 * PI * Ar ** 3))
    ok4 &= bool(abs(Jr - Jr2) < 1e-11 * abs(Jr2))
    gates["G4_radial_control"] = {"pass": ok4, "J_half_mesh": J20, "J_mesh": J40, "radial_exact": RADIAL,
                                  "gap": J40 - RADIAL}
    save()

    # Measurements
    meas = R["measure"]
    fams = {M: Family(M) for M in (1, 2, 4, 8, 16)}

    # M0: Lemma U replication (p = t fixed, M = 1)
    st0 = [s for s in start_bodies(fams[1], e, 0.5, rng, 2) if s[0] != "warp"]      # p = t starts only
    b0, r0 = optimise(fams[1], e, st0, fix_A=True, label="M0_lemmaU")
    meas["M0_lemmaU"] = {"best": body_record(fams[1], e, b0), "runs": r0}
    save()

    best_prev = None
    stage_best = {}
    plan = ((1, 3, 500), (2, 6, 500), (4, 4, 500), (8, 2, 400), (16, 0, 200))
    for M, n_random, maxiter in plan:
        if time.time() - t_start > budget_minutes * 60.0 * (0.55 if M == 16 else 0.8):
            meas["M%d" % M] = {"skipped": "time budget"}
            print("STAGE M=%d skipped (time budget)" % M, flush=True)
            continue
        fam = fams[M]
        starts = []
        if best_prev is not None and fam.M == 2 * best_prev[0].M:
            starts.append(("embedded", fam.embed_from(best_prev[0], best_prev[1])))
        if not starts and M > 8:
            meas["M%d" % M] = {"skipped": "no body to embed"}
            continue
        if M <= 8:
            for l0 in ((0.45, L_HULL, 0.65) if M == 1 else (L_HULL,)):
                starts += [("%s_l%.2f" % (nm, l0), Y0) for nm, Y0 in start_bodies(fam, e, l0, rng, n_random)]
        b, r = optimise(fam, e, starts, maxiter=maxiter, label="M%d" % M, fallback=(M <= 4))
        meas["M%d" % M] = {"best": body_record(fam, e, b), "runs": r}
        if b is not None:
            stage_best[M] = b
            best_prev = (fam, b["Y"])
            print("STAGE M=%d N=%d best J=%.9f below_hull=%.3e above_record=%.3e l=%.6f T1=%.6f T2=%.6f "
                  "accel(0,45,90)=%s,%s,%s slack=%.2e split_err=%.1e kkt=%s start=%s"
                  % (M, N, b["J"], J_HULL_MIN - b["J"], b["J"] - RECORD, b["l"], b["T1"], b["T2"],
                     b["accel_0"], b["accel_45"], b["accel_90"], b["slack"], b["split_error"],
                     b["kkt_residual"], b["start"]), flush=True)
        save()

    # Refinement of the best body with M <= 8 to 2N steps
    ref = None
    if stage_best and time.time() - t_start < budget_minutes * 60.0 * 0.8:
        Mb = min((M for M in stage_best if M <= 8), key=lambda M: stage_best[M]["J"], default=None)
        if Mb is not None:
            e2 = mesh(2 * N)
            ref, rr = optimise(fams[Mb], e2, [("refined", refine(stage_best[Mb]["Y"]))], maxiter=300,
                               label="refine_M%d" % Mb, fallback=False)
            meas["refine"] = {"M": Mb, "best": body_record(fams[Mb], e2, ref), "runs": rr}
            if ref is not None:
                print("STAGE refine M=%d N=%d best J=%.9f below_hull=%.3e above_record=%.3e slack=%.2e"
                      % (Mb, 2 * N, ref["J"], J_HULL_MIN - ref["J"], ref["J"] - RECORD, ref["slack"]),
                      flush=True)
    else:
        meas["refine"] = {"skipped": "time budget or no body"}
    save()

    # G5, G6: every reported body is exactly admissible and its two evaluations agree; nesting
    reported = [stage_best[M] for M in sorted(stage_best)] + ([ref] if ref is not None else [])
    ok5 = bool(len(reported) > 0 and all(b["slack"] >= -1e-8 and b["split_error"] <= 1e-9 for b in reported))
    gates["G5_reported_bodies"] = {"pass": ok5, "count": len(reported),
                                   "worst_slack": min([b["slack"] for b in reported], default=None),
                                   "worst_split_error": max([b["split_error"] for b in reported], default=None)}
    Ms = sorted(stage_best)
    ok6 = bool(len(Ms) >= 3 and all(stage_best[Ms[i + 1]]["J"] <= stage_best[Ms[i]]["J"] + 1e-12
                                    for i in range(len(Ms) - 1)))
    gates["G6_nested"] = {"pass": ok6, "stages": Ms}
    gates["all_pass"] = bool(all(v["pass"] for k, v in gates.items() if isinstance(v, dict)))

    # Predictions (PREREG-ARM20A.md)
    P = R["pred"]
    J1 = stage_best[1]["J"] if 1 in stage_best else None
    J2 = stage_best[2]["J"] if 2 in stage_best else None
    all_best = min(reported, key=lambda b: b["J"]) if reported else None
    J8 = min((stage_best[M]["J"] for M in stage_best if M <= 8), default=None)
    P["D1_gates"] = gates["all_pass"]
    P["D2_M1_no_gain"] = None if J1 is None else bool(J1 >= J_HULL_MIN - 1e-6)
    P["D3_M2_beats_hull_1e-4"] = None if J2 is None else bool(J2 <= J_HULL_MIN - 1e-4)
    P["D4a_M8_at_most_2.1430"] = None if J8 is None else bool(J8 <= 2.1430)
    P["D4b_below_record"] = None if all_best is None else bool(all_best["J"] < RECORD - 1e-7)
    if all_best is not None and all_best["J"] <= J_HULL_MIN - 1e-4:
        a0, a90 = all_best["accel_0"], all_best["accel_90"]
        P["D5_record_like_acceleration"] = bool((a0 is None or a0 >= 2.0) and a90 is not None and a90 <= 1.3)
    else:
        P["D5_record_like_acceleration"] = None
    b0J = None if b0 is None else b0["J"]
    P["D6_lemmaU"] = None if b0 is None else bool(abs(b0J - J_HULL_MIN) < 1e-6 and abs(b0["l"] - L_HULL) < 1e-3)
    R["summary"] = {"best_J": None if all_best is None else all_best["J"],
                    "best_below_hull_by": None if all_best is None else J_HULL_MIN - all_best["J"],
                    "best_above_record_by": None if all_best is None else all_best["J"] - RECORD,
                    "J_by_M": {str(M): stage_best[M]["J"] for M in Ms},
                    "lemmaU_J": b0J}
    save()

    for name, gd in gates.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % gates["all_pass"])
    print("CHECK G2 worst_abs_error=%.3e" % worst)
    print("CHECK G3 worst_exact_vs_brute=%.3e worst_conservative_slack=%.3e" % (worst_gap, worst_cons))
    print("CHECK G4 radial J_half=%.9f J=%.9f exact=%.9f gap=%.3e" % (J20, J40, RADIAL, J40 - RADIAL))
    if b0 is not None:
        print("MEASURE M0 lemmaU J=%.9f l=%.6f hull_min=%.9f" % (b0["J"], b0["l"], J_HULL_MIN))
    for M in Ms:
        print("MEASURE M=%d J=%.9f below_hull=%.3e above_record=%.3e" %
              (M, stage_best[M]["J"], J_HULL_MIN - stage_best[M]["J"], stage_best[M]["J"] - RECORD))
    for key, v in P.items():
        print("PRED %s %s" % (key, "not graded" if v is None else ("HELD" if v else "FAILED")))
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results-arm20a")
    ap.add_argument("--budget-minutes", type=float, default=170.0)
    ap.add_argument("--steps", type=int, default=40)
    args = ap.parse_args(argv)
    R = run(args.out, budget_minutes=args.budget_minutes, N=args.steps)
    return 0 if R["gates"]["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
