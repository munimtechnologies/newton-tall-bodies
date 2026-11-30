#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13b pilot (PREREG-ARM13B.md, NOTE-ARM13B-DP.md): the first dynamic programme over
(area, inradius, inradius slope) for a lower bound on Newton's infinite-height drag J_inf, for the class C0 of
bodies whose highest point is above the centre of the base (u(0) = 1; every centrally symmetric body is in C0).

State at node t_k = k/N: (j, b, s) with
  j  fine area bin:      A(t_k) in (a_(j-1), a_j], a_j = j h (bin 0 is A = 0);
  b  inradius bin:       rho(t_k) in (r_(b-1), r_b], r_b = b / R (bin 0 is rho = 0);
  s  slope-bound index:  SIG[s] <= |rho'(t_k+)|   (Lemma S of NOTE-ARM13B-DP.md).
Start (k = 0): A = pi (bin nA), rho = 1 exactly, s = 0. End (k = N): A = 0 (bin 0).

Cell charge for [t_k, t_(k+1)] and a transition (j, b, s) -> (j', c, s'): the best kappa in KAPPAS of
  kappa * Dsel(j - j') + G_k(b, s, jc(j), kappa),
where Dsel is a lower (kappa >= 0) or upper (kappa < 0) bound on the area drop, and G_k is the sub-interval sum of
the least, over the P-intervals that can hold a level, of [Phi (1 - FM) - margin + psi_kappa(0) P_(i+1)]
(Lemmas A, B', C and the sub-interval scheme of NOTE-ARM13A-CELL.md). G_k depends on the area only through the
coarse bin jc(j) of A(t_k), so the charge depends on (j, j') only through (jc(j), j - j').

Rigour: as in lemma_b.py, a float computation with written relative and absolute margins, not interval
arithmetic. Every rounding of a law parameter goes the way Lemma B' allows (A up, P down, rho up).

Usage: python arm13b_dp.py OUT_DIR [--quick]     (numpy; the pre-registered plan takes about 1-3 hours)
"""
import json
import math
import os
import sys
import time

import numpy as np

import lemma_b as L

PI = math.pi
A_TOP = math.nextafter(math.pi, 4.0)
FM = 1e-9                  # relative float margin (as lemma_b.FLOAT_MARGIN)
ABS_M = 1e-12              # absolute margin factor on sums whose terms cancel
TOL = 1e-9                 # relative slack in feasibility tests (loosens them)
INF = float("inf")
RECORD_HI = 2.139803452352976302338833548242770941146289757   # certified record body (GRADE-RUN8.md)
OLD_FLOOR = 1.4179         # 1.417908519, the coupled floor for all bodies (Bogosel perimeter bound)

KAPPAS = [-30.0, -10.0, -3.0, -1.0, -0.3, 0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0,
          4.5, 6.0, 9.0, 13.0, 20.0, 30.0, 50.0]          # arm 13a's list
SIG = [0.0, 0.25, 0.5, 0.7, 0.85, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0]

CONFIGS = {
    "A": {"N": 12, "R": 144, "nAc": 48, "mult": 16, "nP": 48, "n_sub": 3, "nq": 40},
    "B": {"N": 16, "R": 192, "nAc": 48, "mult": 16, "nP": 64, "n_sub": 3, "nq": 40},
    "quick": {"N": 4, "R": 24, "nAc": 6, "mult": 3, "nP": 12, "n_sub": 2, "nq": 12},
}
PLAN = ["A", "B"]


def elementary_U(a):
    return min(4.0 + 2.0 * a, 2.0 * PI)


# --------------------------------------------------------------------------------------------- grids
class Grid(object):
    """All grids of one configuration, plus the law table (built once)."""

    def __init__(self, cfg, kappas=None, sig=None, build_laws=True):
        self.cfg = dict(cfg)
        self.N, self.R, self.nAc, self.mult = cfg["N"], cfg["R"], cfg["nAc"], cfg["mult"]
        self.nP, self.n_sub, self.nq = cfg["nP"], cfg["n_sub"], cfg["nq"]
        self.nA = self.nAc * self.mult
        self.kappas = np.array(kappas if kappas is not None else KAPPAS, dtype=float)
        self.sig = np.array(sig if sig is not None else SIG, dtype=float)
        if self.sig[0] != 0.0 or np.any(np.diff(self.sig) <= 0.0):
            raise ValueError("SIG must start at 0 and increase")
        self.nS, self.nK = len(self.sig), len(self.kappas)
        self.p0k = np.where(self.kappas > 0.0, -2.0 * np.sqrt(np.maximum(self.kappas, 0.0) / 3.0) ** 3, 0.0)
        self.h = A_TOP / self.nA
        self.a = np.arange(self.nA + 1, dtype=float) * self.h          # fine area grid (state)
        self.a[-1] = A_TOP
        if not (self.a[-2] < PI):
            raise ValueError("area grid does not bracket pi")
        self.ac = self.a[::self.mult].copy()                             # coarse grid = every mult-th fine value
        self.jc = np.array([-(-j // self.mult) for j in range(self.nA + 1)], dtype=int)   # ceil(j / mult)
        self.r = np.arange(self.R + 1, dtype=float) / self.R             # inradius grid
        self.rlo = np.concatenate(([0.0], self.r[:-1]))
        self.rhi = self.r.copy()
        self.t = np.arange(self.N + 1, dtype=float) / self.N
        self.dP = 2.0 * PI * (1.0 + 4e-12) / self.nP
        self.Pg = np.arange(self.nP + 1, dtype=float) * self.dP          # global P grid
        # max_mean table for Lemma C: Mt[g, i] = M(Pg[i], r_g)
        self.Mt = np.array([[L.max_mean(max(rg, L.RHO_FLOOR), P) for P in self.Pg] for rg in self.r])
        if build_laws:
            self._build_laws()

    def _build_laws(self):
        """LH[m, i, g, q], LM[m, i, g, q]: nodes ('lower' rule) and masses of Law(ac[m], Pg[i], r_g)."""
        nq1 = self.nq + 1
        shape = (self.nAc + 1, self.nP, self.R + 1, nq1)
        self.LH = np.ones(shape)
        self.LM = np.zeros(shape)
        for m in range(1, self.nAc + 1):
            for i in range(1, self.nP):
                for g in range(self.R + 1):
                    law = L.Law(self.ac[m], self.Pg[i], max(self.r[g], L.RHO_FLOOR))
                    for q, (hh, mm) in enumerate(law.nodes(self.nq, "lower")):
                        self.LH[m, i, g, q] = hh
                        self.LM[m, i, g, q] = mm
        # i = 0 (P = 0) and m = 0 (A = 0) laws carry no mass: Phi = 0.

    def qup(self, x):
        """Index of the smallest inradius grid value >= x (x <= 1): rounding rho UP (Lemma B')."""
        return np.minimum(np.searchsorted(self.r, x, side="left"), self.R)

    def sidx(self, x):
        """Largest slope index with SIG <= x (rounded down; x is a lower bound on |rho'|)."""
        x = max(0.0, float(x))
        return int(np.searchsorted(self.sig, x * (1.0 - 1e-12), side="right") - 1)

    def area_bin(self, A):
        return int(np.searchsorted(self.a, A, side="left"))

    def rho_bin(self, rho):
        return int(np.searchsorted(self.r, rho, side="left"))


def rho_eff(G, k, b):
    """(lower, upper) bound on rho(t_k) in inradius bin b; exactly 1 at k = 0."""
    if k == 0:
        return 1.0, 1.0
    return float(G.rlo[b]), float(G.rhi[b])


def cell_frame(G, k, b):
    """Data of cell k that depend only on (k, b): anchors and the lower bound on rho over the cell."""
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    rl, rh = rho_eff(G, k, b)
    anchors = [(0.0, 1.0)]
    if k >= 1:
        anchors.append((t0, rl))
    if k + 1 < G.N:
        rho_lo = max(rl * (1.0 - t1) / (1.0 - t0), 1.0 - t1) * (1.0 - 1e-12)
    else:
        rho_lo = 0.0
    return rl, rh, anchors, rho_lo


def p_allowed(G, A_hi, A_lo, rho_lo):
    """Mask over P-intervals [Pg[i], Pg[i+1]] that meet [Pmin, Pmax] (NOTE-ARM13B-DP.md, Lemma P)."""
    Pmin = max(2.0 * PI * rho_lo, 2.0 * math.sqrt(PI * max(A_lo, 0.0))) * (1.0 - 1e-12)
    Pmax = elementary_U(A_hi) * (1.0 + 1e-12)
    if rho_lo > 0.0:
        Pmax = min(Pmax, 2.0 * A_hi / rho_lo * (1.0 + 1e-12))
    i = np.arange(G.nP)
    return (G.Pg[i + 1] >= Pmin) & (G.Pg[i] <= Pmax)


def gamma_vec(h, tb, anchors):
    g = np.zeros_like(h)
    for s0, r0 in anchors:
        if s0 < tb:
            g = np.maximum(g, (r0 - h) / (tb - s0))
    return g


def psi_vec(kap, x):
    """psi_kappa(x) - psi_kappa(0), and the size of its terms (for the absolute margin)."""
    lam = np.sqrt(np.maximum(kap, 0.0) / 3.0)
    p0 = np.where(kap > 0.0, -2.0 * lam ** 3, 0.0)
    val = np.where(x >= lam, x ** 3 - kap * x, -2.0 * lam ** 3) - p0
    mag = x ** 3 + np.abs(kap) * x + np.abs(p0)
    return val, mag


# --------------------------------------------------------------------------------------------- G tables
def g_cell(G, k, b, s, m, sub):
    """L for one sub-interval: array over kappa of min over P-intervals; None if no interval can hold a level."""
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    rl, rh, anchors, rho_lo = cell_frame(G, k, b)
    ta = t0 + (t1 - t0) * sub / G.n_sub
    tb = t0 + (t1 - t0) * (sub + 1) / G.n_sub
    r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
    rho_up = max(rh - G.sig[s] * (ta - t0), L.RHO_FLOOR)
    gu = int(G.qup(rho_up))
    A_hi = float(G.ac[m])
    A_lo = float(G.ac[m - 1]) * r2 * (1.0 - 1e-12)
    allowed = p_allowed(G, A_hi, A_lo, rho_lo)
    allowed &= ~(G.Mt[gu, 1:] * (1.0 + 1e-9) < 2.0 * A_lo)          # Lemma C
    idx = np.nonzero(allowed)[0]
    if idx.size == 0:
        return None
    Pi = G.Pg[idx]
    rp = np.where(Pi > 0.0, np.minimum(rho_up, 2.0 * A_hi / np.where(Pi > 0.0, Pi, 1.0)), rho_up)
    gl = G.qup(rp)
    H = G.LH[m, idx, gl, :]
    M = G.LM[m, idx, gl, :]
    gam = gamma_vec(H, tb, anchors)[:, :, None]
    v, mg = psi_vec(G.kappas[None, None, :], gam)
    phi = (v * M[:, :, None]).sum(axis=1)
    phm = (mg * M[:, :, None]).sum(axis=1)
    phi = np.maximum(phi * (1.0 - FM) - ABS_M * phm, 0.0)
    val = phi + G.p0k[None, :] * G.Pg[idx + 1][:, None]
    return val.min(axis=0)


def g_table(G, k, need):
    """Gk[b, s, m, kappa]: the area-free part of the cell-k charge for inradius bin b, slope index s, coarse
    area bin m (A(t_k) <= ac[m]) and kappa. inf: the combination admits no body (Lemma C, empty P range).
    Only (b, s) with need[b, s] are computed; the rest stay inf."""
    Gk = np.full((G.R + 1, G.nS, G.nAc + 1, G.nK), INF)
    Gk[:, :, 0, :] = 0.0              # A(t_k) = 0: the body is gone, J >= 0 and the drop is 0
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    for b in range(G.R + 1):
        for s in range(G.nS):
            if not need[b, s]:
                continue
            for m in range(1, G.nAc + 1):
                acc = np.zeros(G.nK)
                mag = np.zeros(G.nK)
                ok = True
                for sub in range(G.n_sub):
                    Ls = g_cell(G, k, b, s, m, sub)
                    if Ls is None:
                        ok = False
                        break
                    delta = (t1 - t0) / G.n_sub
                    acc += delta * Ls
                    mag += delta * np.abs(Ls)
                if ok:
                    Gk[b, s, m, :] = acc - FM * mag
    return Gk


# --------------------------------------------------------------------------------------------- edge charges
def dsel(G):
    """Dlo[d], Dhi[d]: lower and upper bounds on the area drop A(t_k) - A(t_k+1) when j - j' = d."""
    d = np.arange(G.nA + 1, dtype=float)
    return (d - 1.0) * G.h - 1e-12, (d + 1.0) * G.h + 1e-12


def etab(G, Gbs, Dlo, Dhi, with_kappa=False):
    """E[m, d] = max over kappa of [kappa Dsel(d) + Gbs[m, kappa]] minus the float margin, m = 0..nAc."""
    kap = G.kappas
    Gbs = np.asarray(Gbs, dtype=float)
    D = np.where(kap[:, None] >= 0.0, Dlo[None, :], Dhi[None, :])          # (nK, nD)
    lin = kap[:, None] * D
    GT = Gbs.T                                                              # (nK, nAc+1)
    tot = lin[:, None, :] + GT[:, :, None]                                  # (nK, nAc+1, nD)
    tot -= FM * (np.abs(lin)[:, None, :] + np.abs(np.where(np.isfinite(GT), GT, 0.0))[:, :, None])
    best = tot.max(axis=0)
    if with_kappa:
        return best, kap[tot.argmax(axis=0)]
    return best


def state_mask(G, k):
    """Necessary conditions on a state at node k, 1 <= k < N: A(t_k) >= pi (1 - t_k)^2, pi rho^2 <= A, and
    rho >= 1 - t_k (class C0)."""
    tk = float(G.t[k])
    okA = G.a * (1.0 + TOL) >= PI * (1.0 - tk) ** 2
    okR = G.rlo[None, :] <= np.sqrt(G.a[:, None] / PI) * (1.0 + TOL) + 1e-15
    okC = G.rhi * (1.0 + TOL) + 1e-15 >= 1.0 - tk
    return okA[:, None] & okR & okC[None, :]                                # (nA+1, R+1)


def rho_moves(G, k, b):
    """For bin b at node k: (c, q_c, smax_c) for every bin c that rho(t_k+1) may lie in. q_c is the slope index
    of the chord bounds at t_k+1; smax_c is the largest s that allows c (concavity), -1 if none."""
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    dt = t1 - t0
    rl, rh = rho_eff(G, k, b)
    out = []
    for c in range(0, min(b, G.R) + 1):
        if k + 1 < G.N and G.rhi[c] < rl * (1.0 - t1) / (1.0 - t0) * (1.0 - TOL) - 1e-15:
            continue
        lim = (rh - G.rlo[c]) / dt
        smax = int(np.searchsorted(G.sig, lim * (1.0 + TOL) + 1e-12, side="right") - 1)
        if smax < 0:
            continue
        x = max((rl - G.rhi[c]) / dt, (1.0 - G.rhi[c]) / t1, 0.0)
        out.append((c, G.sidx(x), smax))
    return out


# --------------------------------------------------------------------------------------------- known bodies
def hull_I(c=PI / 4.0):
    return 4.0 * (PI / 2.0 - 3.0 * c + 3.0 * PI * c * c / 4.0 - 2.0 * c ** 3 / 3.0)


BODIES = {
    "cone": {"A": lambda t: PI * (1.0 - t) ** 2, "rho": lambda t: 1.0 - t,
             "cell": lambda t0, t1: PI * ((1 - t0) ** 2 - (1 - t1) ** 2), "total": PI},
    "hull": {"A": lambda t: PI * (1.0 - t), "rho": lambda t: 1.0 - t,
             "cell": lambda t0, t1: hull_I() * ((1 - t0) ** 2 - (1 - t1) ** 2) / 2.0 + (PI / 2.0) * (t1 ** 2 - t0 ** 2),
             "total": 7.0 * PI ** 3 / 96.0},
    "radial": {"A": lambda t: PI * (1.0 - t) ** 1.5, "rho": lambda t: (1.0 - t) ** 0.75,
               "cell": lambda t0, t1: 27.0 * PI / 32.0 * (t1 - t0), "total": 27.0 * PI / 32.0},
}


def body_index(G, name):
    """Index path (j_k, b_k, s_k) of a known body and whether every state and transition passes the programme's
    feasibility tests (a body that fails would expose an unsound test)."""
    bd = BODIES[name]
    js = [G.area_bin(min(bd["A"](float(x)), A_TOP)) for x in G.t]
    js[0], js[-1] = G.nA, 0
    bs = [G.R] + [G.rho_bin(bd["rho"](float(x))) for x in G.t[1:]]
    ss = [0]
    bad = []
    for k in range(G.N):
        j, jn, b, c, s = js[k], js[k + 1], bs[k], bs[k + 1], ss[k]
        if 1 <= k and not state_mask(G, k)[j, b]:
            bad.append("state %d" % k)
        mv = [x for x in rho_moves(G, k, b) if x[0] == c]
        if jn > j:
            bad.append("area up %d" % k)
        if not mv or s > mv[0][2]:
            bad.append("rho move %d" % k)
            ss.append(s)
        else:
            ss.append(max(s, mv[0][1]))
    return {"js": js, "bs": bs, "ss": ss, "bad": bad}


# --------------------------------------------------------------------------------------------- the programme
def run_dp(G, log=None, keep=False, bodies=None):
    """Forward programme. Returns (result dict, Vs, Gs); Vs and Gs (float32 copies, for backtracking only) if
    keep. bodies: dict name -> body_index(...); their cell charges are computed in float64 on the way."""
    nA, R, nS = G.nA, G.R, G.nS
    Dlo, Dhi = dsel(G)
    jj = np.arange(nA + 1)
    DD = jj[:, None] - jj[None, :]                 # d = j - j'
    neg = DD < 0
    DDc = np.where(neg, 0, DD)
    JC = G.jc[:, None]
    V = np.full((nA + 1, R + 1, nS), INF)
    V[nA, R, 0] = 0.0
    Vs = [V.astype(np.float32)] if keep else None
    Gs = [] if keep else None
    bodies = bodies or {}
    bcharge = {n: [] for n in bodies}
    for k in range(G.N):
        t_g = time.time()
        need = np.isfinite(V).any(axis=0)
        for n, bi in bodies.items():
            need[bi["bs"][k], bi["ss"][k]] = True
        Gk = g_table(G, k, need)
        t_g = time.time() - t_g
        for n, bi in bodies.items():
            j, jn, b, s = bi["js"][k], bi["js"][k + 1], bi["bs"][k], bi["ss"][k]
            e = float(etab(G, Gk[b, s], Dlo, Dhi)[G.jc[j], j - jn]) if jn <= j else INF
            bcharge[n].append(e)
        Vn = np.full((nA + 1, R + 1, nS), INF)
        for b in range(R + 1):
            if not np.isfinite(V[:, b, :]).any():
                continue
            Y = np.full((nA + 1, nS), INF)
            for s in range(nS):
                col = V[:, b, s]
                rows = np.nonzero(np.isfinite(col))[0]
                if rows.size == 0:
                    continue
                E = etab(G, Gk[b, s], Dlo, Dhi)                       # (nAc+1, nD)
                Mx = col[rows][:, None] + E[JC[rows], DDc[rows]]
                Mx[neg[rows]] = INF
                Y[:, s] = Mx.min(axis=0)
            PY = np.minimum.accumulate(Y, axis=1)
            for c, q, smax in rho_moves(G, k, b):
                if q <= smax:
                    Vn[:, c, q] = np.minimum(Vn[:, c, q], PY[:, q])
                    if smax > q:
                        Vn[:, c, q + 1:smax + 1] = np.minimum(Vn[:, c, q + 1:smax + 1], Y[:, q + 1:smax + 1])
                else:
                    Vn[:, c, q] = np.minimum(Vn[:, c, q], PY[:, smax])
        if k + 1 < G.N:
            Vn[~state_mask(G, k + 1), :] = INF
        else:
            Vn[1:, :, :] = INF
        V = Vn
        if keep:
            Vs.append(V.astype(np.float32))
            Gs.append(Gk.astype(np.float32))
        if log:
            fin = V[np.isfinite(V)]
            log("STEP k=%d g_seconds=%.1f need=%d states_finite=%d min=%.9f" %
                (k, t_g, int(need.sum()), fin.size, float(fin.min()) if fin.size else INF))
    value = float(np.min(V[0]))
    floor = value - 1e-9 * (1.0 + abs(value))
    return {"value": value, "floor": floor, "body_charges": bcharge}, Vs, Gs


def backtrack(G, Vs, Gs):
    """One (near-)optimal index path, node by node, with each cell's charge and best kappa (diagnostic only:
    float32 copies are used here, never for the floor)."""
    Dlo, Dhi = dsel(G)
    Vend = Vs[G.N].astype(float)
    c0, s0 = np.unravel_index(int(np.argmin(Vend[0])), Vend[0].shape)
    nodes = [(G.N, 0, int(c0), int(s0), float(Vend[0, c0, s0]), None, None)]
    for k in range(G.N - 1, -1, -1):
        V = Vs[k].astype(float)
        jn, cn, sn = nodes[-1][1], nodes[-1][2], nodes[-1][3]
        best = None
        for b in range(G.R + 1):
            if not np.isfinite(V[:, b, :]).any():
                continue
            for c, q, smax in rho_moves(G, k, b):
                if c != cn:
                    continue
                for s in range(G.nS):
                    if s > smax or max(s, q) != sn or not np.isfinite(V[:, b, s]).any():
                        continue
                    E, kk = etab(G, Gs[k][b, s], Dlo, Dhi, with_kappa=True)
                    jp = np.arange(jn, G.nA + 1)
                    e = E[G.jc[jp], jp - jn]
                    tot = V[jp, b, s] + e
                    i = int(np.argmin(tot))
                    if np.isfinite(tot[i]) and (best is None or tot[i] < best[0]):
                        best = (float(tot[i]), int(jp[i]), b, s, float(e[i]), float(kk[G.jc[jp[i]], jp[i] - jn]))
        if best is None:
            break
        nodes.append((k, best[1], best[2], best[3], float(V[best[1], best[2], best[3]]), best[4], best[5]))
    nodes.reverse()
    return [{"k": k, "t": float(G.t[k]), "A_bin": [float(G.a[j - 1]) if j > 0 else 0.0, float(G.a[j])],
             "rho_bin": [float(G.rlo[b]), float(G.rhi[b])], "slope_bound": float(G.sig[s]), "value_to_here": v,
             "next_cell_charge": e, "next_cell_kappa": kk} for (k, j, b, s, v, e, kk) in nodes]


# --------------------------------------------------------------------------------------------- main
def run_config(tag, cfg, log):
    t_start = time.time()
    G = Grid(cfg)
    log("LAWS %s built seconds=%.0f" % (tag, time.time() - t_start))
    bidx = {n: body_index(G, n) for n in BODIES}
    res, Vs, Gs = run_dp(G, log=log, keep=True, bodies=bidx)
    path = backtrack(G, Vs, Gs)
    bodies = {}
    for n, bi in bidx.items():
        ch = res["body_charges"][n]
        cells = [{"k": k, "charge": ch[k], "truth": BODIES[n]["cell"](float(G.t[k]), float(G.t[k + 1]))}
                 for k in range(G.N)]
        bodies[n] = {"feasible": not bi["bad"], "infeasible_steps": bi["bad"], "charge": float(sum(ch)),
                     "truth": BODIES[n]["total"], "max_cell_excess": max(c["charge"] - c["truth"] for c in cells),
                     "cells": cells}
    return {"config": cfg, "kappas": list(map(float, G.kappas)), "sig": list(map(float, G.sig)),
            "value": res["value"], "floor": res["floor"], "seconds": time.time() - t_start, "path": path,
            "bodies": bodies}


def main(argv):
    out_dir = argv[1] if len(argv) > 1 else "arm13b_out"
    quick = "--quick" in argv
    os.makedirs(out_dir, exist_ok=True)

    def log(msg):
        print(msg)
        sys.stdout.flush()

    plan = ["quick"] if quick else PLAN
    allres = {}
    for tag in plan:
        r = run_config(tag, CONFIGS[tag], log)
        allres[tag] = r
        for n, bp in r["bodies"].items():
            log("BODY %s %s feasible=%s charge=%.9f truth=%.9f max_cell_excess=%.3e" %
                (tag, n, bp["feasible"], bp["charge"], bp["truth"], bp["max_cell_excess"]))
        cfg = r["config"]
        log("RUN %s N=%d R=%d nA=%d nAc=%d nP=%d n_sub=%d nq=%d floor=%.9f seconds=%.0f" %
            (tag, cfg["N"], cfg["R"], cfg["nAc"] * cfg["mult"], cfg["nAc"], cfg["nP"], cfg["n_sub"], cfg["nq"],
             r["floor"], r["seconds"]))
        with open(os.path.join(out_dir, "arm13b_results.json"), "w") as fh:
            json.dump(allres, fh, indent=1)
    gates = {}
    for tag, r in allres.items():
        gates["K1_%s_bodies_feasible_and_cells_below_truth" % tag] = all(
            bp["feasible"] and bp["max_cell_excess"] <= 1e-9 for bp in r["bodies"].values())
        gates["K2_%s_floor_below_body_charges_and_record" % tag] = (
            r["floor"] <= min(bp["charge"] for bp in r["bodies"].values()) + 1e-9 and r["floor"] <= RECORD_HI)
    preds = {}
    if "A" in allres:
        preds["P13b_1_A_floor_in_1_00_1_40"] = 1.00 <= allres["A"]["floor"] <= 1.40
        preds["P13b_3_A_floor_below_1_4179"] = allres["A"]["floor"] < OLD_FLOOR
    if "A" in allres and "B" in allres:
        preds["P13b_2_B_above_A"] = allres["B"]["floor"] > allres["A"]["floor"]
        preds["P13b_4_B_floor_below_pi_over_2"] = allres["B"]["floor"] < PI / 2.0
    summary = {"floors": {t: allres[t]["floor"] for t in allres}, "gates": gates, "predictions": preds,
               "old_floor": OLD_FLOOR, "pi_over_2": PI / 2.0}
    allres["summary"] = summary
    with open(os.path.join(out_dir, "arm13b_results.json"), "w") as fh:
        json.dump(allres, fh, indent=1)
    log("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
