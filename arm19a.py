#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 19a: tests of per-direction floors for Newton's problem at infinite height.

Pre-registered in PREREG-ARM19A.md; derivations in NOTE-ARM19-PERDIRECTION.md.
Setting: u concave on the unit disk D, level sets S_t with support function h(theta, t),
v = -h_t, rho = h + h_thetatheta, J = iint v^3 rho dtheta dt. Splitting (A): J = T1 + T2 with
T1 = iint h v^3 and T2 = (3/2) iint v^2 d_t(h_theta^2) = iint v^3 h_thetatheta.

Three exact families:
  two-schedule bodies  S_t = (1 - p(t)) D + b(t) [-e, e]       (p convex, p'' >= b'')
  power family         h = (1 - t + t (l |cos theta|)^q)^(1/q)   (q >= 1)
  ruffled radial body  h = x^(3/4) (1 + eps (1 - x) cos(k theta)), x = 1 - t
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

PI = math.pi
L_HULL = (3 * PI - math.sqrt(9 * PI * PI - 64)) / 8  # 0.555271...
RADIAL = 27 * PI / 32


# ---------------------------------------------------------------- closed forms
def I1(m):
    """int_0^{2pi} (1 - m|cos|)^3 dtheta, valid for m <= 1."""
    return 2 * PI - 12 * m + 3 * PI * m ** 2 - (8.0 / 3.0) * m ** 3


def hull(l):
    """(T1, T2, J) of the segment hull B_l = conv(D x {0}, [-l, l] x {1})."""
    t1 = PI - 4 * l + (8.0 / 3.0) * l ** 3 - (3 * PI / 8) * l ** 4
    t2 = (3 * PI / 2) * l ** 2 - 4 * l ** 3 + (3 * PI / 8) * l ** 4
    return t1, t2, t1 + t2


J_HULL_MIN = hull(L_HULL)[2]


def abs_cos_moment(n):
    """int_0^{2pi} |cos theta|^n dtheta."""
    return 4 * (math.sqrt(PI) / 2) * math.gamma((n + 1) / 2) / math.gamma(n / 2 + 1)


def JF(l):
    """Per-direction floor for T1 with a centred segment top of half-length l (NOTE-ARM18 s2)."""
    k = l ** (4.0 / 3.0) if l > 0 else 0.0
    return (27.0 / 64.0) * (2 * PI - 3 * k * abs_cos_moment(4.0 / 3.0)
                            + 3 * k * k * abs_cos_moment(8.0 / 3.0) - k ** 3 * abs_cos_moment(4))


def cj_floor(l):
    """Right-hand side of conjecture C-J: JF(l) + T2_hull(l)."""
    return JF(l) + hull(l)[1]


# ----------------------------------------------------------- two-schedule family
GL_X, GL_W = np.polynomial.legendre.leggauss(40)
T_GL = 0.5 * (GL_X + 1.0)
W_GL = 0.5 * GL_W


def _F(A, B):
    return 2 * PI * A ** 3 - 12 * A ** 2 * B + 3 * PI * A * B ** 2 - (8.0 / 3.0) * B ** 3


def _G(A, B):
    return 3 * PI * A ** 2 * B - 8 * A * B ** 2 + (3 * PI / 4) * B ** 3


def two_schedule_poly(pc, bc):
    """(J, T2) for polynomial schedules p, b (coefficients in increasing powers of t). Exact
    for degree <= 70 (40-point Gauss-Legendre)."""
    P = np.polynomial.Polynomial(pc)
    Bp = np.polynomial.Polynomial(bc)
    A = P.deriv()(T_GL)
    B = Bp.deriv()(T_GL)
    p = P(T_GL)
    b = Bp(T_GL)
    jt = (1 - p) * _F(A, B) + 4 * b * A ** 3
    t2 = b * _G(A, B)
    return float(np.dot(W_GL, jt)), float(np.dot(W_GL, t2))


def two_schedule_poly_valid(pc, bc, n=2001, tol=1e-12):
    P = np.polynomial.Polynomial(pc)
    Bp = np.polynomial.Polynomial(bc)
    t = np.linspace(0, 1, n)
    A = P.deriv()(t)
    B = Bp.deriv()(t)
    Ad = P.deriv(2)(t)
    Bd = Bp.deriv(2)(t)
    ok = (abs(P(0.0)) < tol and abs(Bp(0.0)) < tol and abs(P(1.0) - 1) < 1e-12
          and np.all(A >= -tol) and np.all(Ad >= -tol) and np.all(Ad - Bd >= -tol)
          and np.all(A - B >= -tol) and np.all(Bp(t) >= -tol) and np.all(P(t) <= 1 + tol))
    return bool(ok)


def two_schedule_pw(A, B):
    """(J, T2, l) for piecewise-constant p' = A_i, b' = B_i on N equal steps. Exact: on each
    step the integrand is linear in t, so the midpoint rule is exact."""
    A = np.asarray(A, float)
    B = np.asarray(B, float)
    N = len(A)
    dt = 1.0 / N
    p_end = np.cumsum(A) * dt
    b_end = np.cumsum(B) * dt
    p_mid = p_end - 0.5 * A * dt
    b_mid = b_end - 0.5 * B * dt
    jt = (1 - p_mid) * _F(A, B) + 4 * b_mid * A ** 3
    t2 = b_mid * _G(A, B)
    return float(jt.sum() * dt), float(t2.sum() * dt), float(b_end[-1])


def two_schedule_pw_grad(A, B):
    A = np.asarray(A, float)
    B = np.asarray(B, float)
    N = len(A)
    dt = 1.0 / N
    p_end = np.cumsum(A) * dt
    b_end = np.cumsum(B) * dt
    p_mid = p_end - 0.5 * A * dt
    b_mid = b_end - 0.5 * B * dt
    F = _F(A, B)
    FA = 6 * PI * A ** 2 - 24 * A * B + 3 * PI * B ** 2
    FB = -12 * A ** 2 + 6 * PI * A * B - 8 * B ** 2
    A3 = A ** 3
    sufF = np.cumsum(F[::-1])[::-1] - F
    sufA3 = np.cumsum(A3[::-1])[::-1] - A3
    gA = dt * ((1 - p_mid) * FA + 12 * b_mid * A ** 2) - dt * dt * (0.5 * F + sufF)
    gB = dt * (1 - p_mid) * FB + 4 * dt * dt * (0.5 * A3 + sufA3)
    return np.concatenate([gA, gB])


def pw_constraints(N, l_fix=None, fix_A=False):
    dt = 1.0 / N
    rows = []
    for i in range(N - 1):
        r = np.zeros(2 * N); r[i + 1] = 1; r[i] = -1; rows.append(r)            # p convex
        r = np.zeros(2 * N); r[i + 1] = 1; r[i] = -1; r[N + i + 1] = -1; r[N + i] = 1
        rows.append(r)                                                          # p'' >= b''
    for i in range(N):
        r = np.zeros(2 * N); r[i] = 1; r[N + i] = -1; rows.append(r)            # v >= 0 at theta=0
        r = np.zeros(2 * N); r[N:N + i + 1] = dt; rows.append(r)                # b >= 0
    r = np.zeros(2 * N); r[0] = 1; rows.append(r)                               # p' >= 0
    G = np.array(rows)
    eq = []
    rhs = []
    if not fix_A:   # with A fixed to 1 the sum row would duplicate the A_i = 1 rows
        eq.append(np.r_[np.full(N, dt), np.zeros(N)]); rhs.append(1.0)
    if l_fix is not None:
        eq.append(np.r_[np.zeros(N), np.full(N, dt)]); rhs.append(l_fix)
    if fix_A:
        for i in range(N):
            r = np.zeros(2 * N); r[i] = 1; eq.append(r); rhs.append(1.0)
    return G, np.array(eq), np.array(rhs)


def pw_feasible(x, G, E, rhs, tol=1e-9):
    return bool(np.all(G @ x >= -tol) and np.all(np.abs(E @ x - rhs) <= 1e-9))


def pw_starts(N, l0):
    t = (np.arange(N) + 0.5) / N
    edges = np.linspace(0, 1, N + 1)
    out = [("hull", np.r_[np.ones(N), np.full(N, l0)])]
    for g in (1.15, 1.35):
        s = edges ** g
        Aw = np.diff(s) * N
        out.append((f"warp{g}", np.r_[Aw, l0 * Aw]))
    if l0 <= 0.5:   # p = t, b = l0 (2t - t^2): example E1 shape
        bb = l0 * (2 * edges - edges ** 2)
        out.append(("concave-b", np.r_[np.ones(N), np.diff(bb) * N]))
    # overshoot shape like E2: b' = l0 (c - 2(c-1) t), c chosen so that b'(0) <= 1
    c = min(2.5, 1.0 / max(l0, 1e-9))
    bb = l0 * (c * edges - (c - 1) * edges ** 2)
    if np.all(bb >= 0):
        out.append(("overshoot-b", np.r_[np.ones(N), np.diff(bb) * N]))
    del t
    return out


def optimise_two_schedule(N=40, l_fix=None, fix_A=False, l_starts=(0.45, L_HULL, 0.65), maxiter=800):
    from scipy.optimize import minimize
    G, E, rhs = pw_constraints(N, l_fix, fix_A)
    cons = [{"type": "ineq", "fun": lambda x: G @ x, "jac": lambda x: G},
            {"type": "eq", "fun": lambda x: E @ x - rhs, "jac": lambda x: E}]
    fun = lambda x: two_schedule_pw(x[:N], x[N:])[0]
    jac = lambda x: two_schedule_pw_grad(x[:N], x[N:])
    best = None
    runs = []
    l_list = [l_fix] if l_fix is not None else list(l_starts)
    for l0 in l_list:
        for name, x0 in pw_starts(N, l0):
            if fix_A and name != "hull" and not name.endswith("-b"):
                continue
            try:
                res = minimize(fun, x0, jac=jac, method="SLSQP", constraints=cons,
                               options={"maxiter": maxiter, "ftol": 1e-13})
                x = res.x
            except Exception as exc:  # report, never hide
                runs.append({"start": name, "l0": l0, "error": repr(exc)})
                continue
            feas = pw_feasible(x, G, E, rhs)
            J, T2, l = two_schedule_pw(x[:N], x[N:])
            runs.append({"start": name, "l0": round(l0, 6), "J": J, "T2": T2, "l": l,
                         "feasible": feas, "status": int(res.status), "message": str(res.message)})
            if feas and (best is None or J < best["J"]):
                best = {"J": J, "T2": T2, "l": l, "A": x[:N].tolist(), "B": x[N:].tolist(),
                        "start": name}
    return best, runs


# ---------------------------------------------------------------- power family
def tanh_sinh_quarter(hstep=1.0 / 64, zmax=6.0):
    """Nodes on [0, pi/2] as (theta, delta = pi/2 - theta, weight), computed without
    cancellation near either end."""
    z = np.arange(-zmax, zmax + hstep / 2, hstep)
    u = 0.5 * PI * np.sinh(z)
    w = 0.5 * PI * np.cosh(z) / np.cosh(u) ** 2 * hstep
    one_minus = 2.0 / (np.exp(2 * u) + 1.0)
    one_plus = 2.0 / (np.exp(-2 * u) + 1.0)
    theta = 0.25 * PI * one_plus
    delta = 0.25 * PI * one_minus
    w = 0.25 * PI * w
    keep = (delta > 1e-100) & (theta > 1e-300) & (w > 0)
    return theta[keep], delta[keep], w[keep]


def powint(e, lna):
    """int_a^1 g^e dg for a = exp(lna) in (0, 1]."""
    if abs(e + 1) < 1e-14:
        return -lna
    return -np.expm1((e + 1) * lna) / (e + 1)


def power_parts(q, l, quad):
    """(T1, T2, J_route1, J_route2) of h = (1 - t + t (l|cos|)^q)^(1/q). Route 1 = T1 + T2 of
    splitting (A); route 2 = iint v^3 rho with the closed-form rho (q > 1 only)."""
    theta, delta, w = quad
    c = np.sin(delta)
    s = np.sin(theta)
    lny = math.log(l) + np.log(c)
    lna = q * lny
    a = np.exp(lna)
    W = -np.expm1(lna)
    n = 4.0 / q - 5.0
    T1d = W ** 2 / q ** 3 * powint(4.0 / q - 3.0, lna)
    a0 = 1.0 - 1.0 / q
    K = a0 * powint(n, lna) + (2.0 / q - 1.0) * powint(n + 1, lna) - (1.0 / q) * powint(n + 2, lna)
    T2d = (3.0 / q ** 2) * l ** 2 * s ** 2 * np.exp((2 * q - 2) * lny) * K
    T1 = 4 * float(np.dot(w, T1d))
    T2 = 4 * float(np.dot(w, T2d))
    J2 = float("nan")
    if q > 1:
        kappa = (q - 1) * np.exp(q * math.log(l) + (q - 2) * np.log(c)) * s ** 2
        c0 = kappa / W
        Pn, Pn1, Pn2 = powint(n, lna), powint(n + 1, lna), powint(n + 2, lna)
        part1 = Pn2 - a * Pn1
        part2 = Pn1 - Pn2 - a * Pn + a * Pn1
        Jrd = (W / q ** 3) * (part1 + c0 * part2)
        J2 = 4 * float(np.dot(w, Jrd))
    return T1, T2, T1 + T2, J2


def power_rho_min(q, l, nt=201, nth=721):
    """Smallest value of rho * g^(2 - 1/q) / (1 - t) on a grid (should be >= 0), plus the
    concavity check h_tt <= 0, by finite differences in t."""
    t = np.linspace(0, 0.999, nt)[:, None]
    th = np.linspace(0, PI / 2 - 1e-6, nth)[None, :]
    c = np.cos(th)
    s = np.sin(th)
    L = l ** q
    g = 1 - t + t * L * c ** q
    bracket = g + (q - 1) * t * L * c ** (q - 2) * s ** 2
    h = g ** (1.0 / q)
    htt = (h[2:] - 2 * h[1:-1] + h[:-2])
    return float(bracket.min()), float(htt.max())


def D_formula(l, quad):
    """dJ/dq at q = 1 (NOTE-ARM19 s4): 4 int_0^{pi/2} Q(l cos)(3 l^2 sin^2 - (1 - l cos)^2)."""
    theta, delta, w = quad
    c = np.sin(delta)
    s = np.sin(theta)
    y = l * c
    Q = 0.5 * (1 - y ** 2) + y * np.log(y)
    return 4 * float(np.dot(w, Q * (3 * l * l * s ** 2 - (1 - y) ** 2)))


# ---------------------------------------------------------------- ruffled radial body
def ruffle_J_closed(eps, k):
    return (RADIAL + eps ** 2 * PI * (117.0 / 192.0 - (9.0 / 64.0) * (k * k - 1))
            + eps ** 4 * (3 * PI / 4) * (1 - k * k) / 40.0)


def ruffle_J_quad(eps, k, nu=60):
    """iint v^3 rho by Gauss-Legendre in u = x^(1/4) (exact: polynomial) and the trapezoid
    rule in theta (exact: trigonometric polynomial of degree <= 4k)."""
    gx, gw = np.polynomial.legendre.leggauss(nu)
    u = 0.5 * (gx + 1)[:, None]
    wu = 0.5 * gw[:, None]
    nth = 8 * k + 8
    th = (2 * PI * np.arange(nth) / nth)[None, :]
    C = np.cos(k * th)
    core = 0.75 + eps * C * (0.75 - 1.75 * u ** 4)          # = u * v
    rr = 1 + eps * (1 - k * k) * (1 - u ** 4) * C            # = rho / u^3
    integrand = 4 * u ** 3 * core ** 3 * rr                 # v^3 rho dx/du
    return float((wu * integrand).sum() * 2 * PI / nth)


def ruffle_admissible(eps, k, nx=4001, nth=721):
    x = np.linspace(1e-6, 1, nx)[:, None]
    th = np.linspace(0, 2 * PI, nth)[None, :]
    C = np.cos(k * th)
    rho = x ** 0.75 * (1 + eps * (1 - k * k) * (1 - x) * C)
    hxx = -(3.0 / 16) * x ** -1.25 - eps * C * ((3.0 / 16) * x ** -1.25 + (21.0 / 16) * x ** -0.25)
    hx = x ** -0.25 * (0.75 + eps * C * (0.75 - 1.75 * x))
    return bool(rho.min() >= -1e-12 and hxx.max() <= 1e-12 and hx.min() > 0)


# ---------------------------------------------------------------- the run
def run(out_dir):
    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)
    R = {"arm": "19a", "gates": {}, "measure": {}, "pred": {}}
    gates = R["gates"]

    # G1: exact two-schedule examples
    ex = {
        "E1": ([0, 1], [0, 1, -0.5], 7 * PI / 4 - 16 / 5, 13 * PI / 32 - 8 / 15, 0.5),
        "E2": ([0, 1], [0, 1, -0.6], 83 * PI / 50 - 5368 / 1875, 327 * PI / 1250 - 236 / 625, 0.4),
        "E3": ([0, 1], [0, 1, -1], 3 * PI / 2 - 8 / 5, -4 / 15, 0.0),
    }
    g1 = {}
    ok1 = True
    for name, (pc, bc, Jx, T2x, l) in ex.items():
        J, T2 = two_schedule_poly(pc, bc)
        val = two_schedule_poly_valid(pc, bc)
        good = val and abs(J - Jx) < 1e-12 and abs(T2 - T2x) < 1e-12
        g1[name] = {"J": J, "J_closed": Jx, "T2": T2, "T2_closed": T2x, "l": l,
                    "T2_hull": hull(l)[1], "T2_minus_hull": T2 - hull(l)[1],
                    "J_hull": hull(l)[2], "JF": JF(l), "cj_floor": cj_floor(l),
                    "valid": val, "pass": good}
        ok1 &= good
    for l in (0.3, L_HULL, 0.8):
        J, T2 = two_schedule_poly([0, 1], [0, l])
        good = abs(J - hull(l)[2]) < 1e-12 and abs(T2 - hull(l)[1]) < 1e-12
        g1[f"hull_{l:.6f}"] = {"J": J, "T2": T2, "pass": good}
        ok1 &= good
    gates["G1_two_schedule_exact"] = {"pass": ok1, "cases": g1}

    # G2: piecewise evaluator against hull and against E1 (convergence), gradient check
    N = 40
    J, T2, l = two_schedule_pw(np.ones(N), np.full(N, 0.5))
    ok2 = abs(J - hull(0.5)[2]) < 1e-12
    errs = []
    for n in (100, 400, 1600):
        e = np.linspace(0, 1, n + 1)
        bb = 0.5 * (2 * e - e ** 2)
        Jn, T2n, _ = two_schedule_pw(np.ones(n), np.diff(bb) * n)
        errs.append(abs(Jn - ex["E1"][2]))
    ok2 &= errs[-1] < 1e-5 and errs[-1] < errs[0]
    rng = np.random.default_rng(19)
    x = np.r_[1 + 0.1 * rng.random(N), 0.4 + 0.1 * rng.random(N)]
    g = two_schedule_pw_grad(x[:N], x[N:])
    fd = np.zeros(2 * N)
    for i in range(2 * N):
        d = np.zeros(2 * N); d[i] = 1e-6
        fd[i] = (two_schedule_pw((x + d)[:N], (x + d)[N:])[0]
                 - two_schedule_pw((x - d)[:N], (x - d)[N:])[0]) / 2e-6
    gerr = float(np.max(np.abs(fd - g)))
    ok2 &= gerr < 1e-6
    gates["G2_piecewise"] = {"pass": bool(ok2), "E1_errors_N100_400_1600": errs, "grad_err": gerr}

    # G3: ruffled radial body
    g3 = {}
    ok3 = True
    for k, eps in ((3, 0.05), (3, 0.1), (3, 0.125), (4, 1 / 15), (2, 0.125)):
        Jq = ruffle_J_quad(eps, k)
        Jc = ruffle_J_closed(eps, k)
        adm = ruffle_admissible(eps, k)
        good = abs(Jq - Jc) < 1e-9 and adm
        g3[f"k{k}_eps{eps:.6f}"] = {"J_quad": Jq, "J_closed": Jc, "admissible": adm, "pass": good}
        ok3 &= good
    ok3 &= ruffle_J_closed(0.125, 3) < RADIAL
    ok3 &= not ruffle_admissible(0.13, 3)
    gates["G3_ruffle"] = {"pass": bool(ok3), "cases": g3}

    # G4: power family
    quad = tanh_sinh_quarter(1.0 / 64)
    quad_c = tanh_sinh_quarter(1.0 / 32)
    g4 = {}
    ok4 = True
    for l in (0.3, L_HULL, 0.8):
        r = power_parts(1.0, l, quad)
        good = abs(r[2] - hull(l)[2]) < 1e-9 and abs(r[1] - hull(l)[1]) < 1e-9
        g4[f"q1_l{l:.6f}"] = {"J": r[2], "J_hull": hull(l)[2], "pass": good}
        ok4 &= good
        r = power_parts(4.0 / 3.0, l, quad)
        good = abs(r[0] - JF(l)) < 1e-9
        g4[f"q43_T1_l{l:.6f}"] = {"T1": r[0], "JF": JF(l), "pass": good}
        ok4 &= good
    for q in (1.1, 4.0 / 3.0, 1.4):
        for l in (0.3, 0.5, 0.7):
            r = power_parts(q, l, quad)
            rc = power_parts(q, l, quad_c)
            rho_min, htt_max = power_rho_min(q, l)
            good = (abs(r[2] - r[3]) < 1e-7 and abs(r[2] - rc[2]) < 1e-9
                    and rho_min >= -1e-12 and htt_max <= 1e-12)
            g4[f"q{q:.4f}_l{l}"] = {"route1": r[2], "route2": r[3], "coarse": rc[2],
                                    "rho_bracket_min": rho_min, "htt_max": htt_max, "pass": good}
            ok4 &= good
    gates["G4_power"] = {"pass": bool(ok4), "cases": g4}

    # G5: derivative formula at q = 1
    g5 = {}
    ok5 = True
    d = 1e-3
    for l in (0.2, L_HULL, 0.8):
        j0, j1, j2 = (power_parts(1.0 + i * d, l, quad)[2] for i in range(3))
        fd = (-3 * j0 + 4 * j1 - j2) / (2 * d)
        Df = D_formula(l, quad)
        good = abs(fd - Df) < 1e-4
        g5[f"l{l:.6f}"] = {"fd": fd, "formula": Df, "pass": good}
        ok5 &= good
    gates["G5_dJdq"] = {"pass": bool(ok5), "cases": g5}

    # G6: Lemma U (p = t): optimum is the hull at l_h
    bestU, runsU = optimise_two_schedule(N=40, fix_A=True, l_starts=(0.4, 0.5, 0.65))
    ok6 = bestU is not None and abs(bestU["J"] - J_HULL_MIN) < 1e-6 and abs(bestU["l"] - L_HULL) < 1e-3
    gates["G6_lemmaU"] = {"pass": bool(ok6), "best_J": None if bestU is None else bestU["J"],
                          "best_l": None if bestU is None else bestU["l"], "runs": runsU}
    gates["all_pass"] = bool(ok1 and ok2 and ok3 and ok4 and ok5 and ok6)

    # M1: two-schedule global minimum
    best, runs = optimise_two_schedule(N=40)
    R["measure"]["M1_two_schedule_min"] = {"best": best, "runs": runs, "J_hull_min": J_HULL_MIN,
                                           "gap_to_hull": None if best is None else best["J"] - J_HULL_MIN}

    # M2: power family scan
    qs = [1.0, 1.025, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 4.0 / 3.0, 1.35, 1.4]
    ls = [round(0.30 + 0.01 * i, 2) for i in range(51)]
    grid = {}
    bestP = None
    for q in qs:
        row = []
        for l in ls:
            Jv = power_parts(q, l, quad)[2]
            row.append(Jv)
            if bestP is None or Jv < bestP["J"]:
                bestP = {"J": Jv, "q": q, "l": l}
        grid[f"{q:.4f}"] = row
    Dl = {f"{l:.6f}": D_formula(l, quad) for l in (0.1, 0.2, 0.3, 0.4, 0.5, L_HULL, 0.6, 0.7, 0.8)}
    R["measure"]["M2_power"] = {"l_grid": ls, "J": grid, "best": bestP, "D": Dl}

    # M3: C-J margins at fixed l
    m3 = {}
    for l in (0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8):
        b2, _ = optimise_two_schedule(N=40, l_fix=l)
        pq = min(power_parts(q, l, quad)[2] for q in qs)
        m3[f"{l}"] = {"cj_floor": cj_floor(l), "two_schedule_min": None if b2 is None else b2["J"],
                      "power_min": pq,
                      "margin_two_schedule": None if b2 is None else b2["J"] - cj_floor(l),
                      "margin_power": pq - cj_floor(l)}
    m3["0.0_ruffle_k3"] = {"cj_floor": cj_floor(0.0), "J": ruffle_J_closed(0.125, 3),
                           "margin": ruffle_J_closed(0.125, 3) - cj_floor(0.0)}
    R["measure"]["M3_CJ_margins"] = m3

    # M4: the C-J floor curve
    lg = [round(0.005 * i, 3) for i in range(201)]
    cf = [cj_floor(l) for l in lg]
    i = int(np.argmin(cf))
    R["measure"]["M4_cj_floor"] = {"l": lg, "floor": cf, "min": cf[i], "argmin": lg[i]}

    # M5: ruffles with eta = x^(3/4)(1-x), largest admissible eps, k = 2..6
    m5 = {}
    for k in range(2, 7):
        eps = min(0.125, 1.0 / (k * k - 1))
        m5[str(k)] = {"eps": eps, "J": ruffle_J_closed(eps, k), "admissible": ruffle_admissible(eps, k)}
    R["measure"]["M5_ruffles"] = m5

    # predictions (PREREG-ARM19A.md)
    P = R["pred"]
    P["D1_gates"] = gates["all_pass"]
    gap = R["measure"]["M1_two_schedule_min"]["gap_to_hull"]
    P["D2_two_schedule_no_gain"] = (gap is not None and gap >= -1e-4)
    Dh = Dl[f"{L_HULL:.6f}"]
    P["D3_power_q1_best_and_D"] = (bestP["q"] == 1.0 and 0.035 <= Dh <= 0.048)
    P["D4_cj_floor_min"] = (2.05 <= cf[i] <= 2.09 and 0.45 <= lg[i] <= 0.60)
    P["D5_cj_margins_positive"] = all(
        (v.get("margin_two_schedule") is None or v["margin_two_schedule"] >= 0) and v["margin_power"] >= 0
        for key, v in m3.items() if not key.startswith("0.0"))
    best_k = min(m5, key=lambda kk: m5[kk]["J"])
    P["D6_ruffle_k3_best"] = (best_k == "3" and abs(m5["3"]["J"] - 2.625293) < 1e-5)
    R["seconds"] = time.time() - t0

    with open(os.path.join(out_dir, "arm19a_results.json"), "w") as f:
        json.dump(R, f, indent=1)
    for name, gdict in gates.items():
        if isinstance(gdict, dict):
            print(f"GATE {name} {'PASS' if gdict['pass'] else 'FAIL'}")
    print(f"GATE all_pass {gates['all_pass']}")
    for name, cases in (("G1", g1), ("G3", g3), ("G5", g5)):
        for key, v in cases.items():
            print(f"CHECK {name} {key} " + " ".join(f"{a}={b}" for a, b in v.items()))
    b = R["measure"]["M1_two_schedule_min"]["best"]
    if b:
        print(f"MEASURE M1 two_schedule_min J={b['J']:.9f} l={b['l']:.6f} T2={b['T2']:.6f} "
              f"gap_to_hull={b['J'] - J_HULL_MIN:.3e} start={b['start']}")
    print(f"MEASURE M2 power_best J={bestP['J']:.9f} q={bestP['q']:.4f} l={bestP['l']}")
    for key, v in Dl.items():
        print(f"MEASURE M2 D(l={key})={v:.6f}")
    for key, v in m3.items():
        print("MEASURE M3 l=" + key + " " + " ".join(f"{a}={b}" for a, b in v.items()))
    print(f"MEASURE M4 cj_floor_min={cf[i]:.6f} at l={lg[i]}")
    for key, v in m5.items():
        print(f"MEASURE M5 k={key} eps={v['eps']:.6f} J={v['J']:.9f} admissible={v['admissible']}")
    for key, v in P.items():
        print(f"PRED {key} {'HELD' if v else 'FAILED'}")
    print(f"SUMMARY seconds={R['seconds']:.1f}")
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results-arm19a")
    args = ap.parse_args(argv)
    R = run(args.out)
    return 0 if R["gates"]["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
