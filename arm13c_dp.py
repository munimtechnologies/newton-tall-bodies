#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13c (PREREG-ARM13C.md, NOTE-ARM13C.md): the three-dimensional inradius programme of arm 13b
(NOTE-ARM13B-DP.md), rewritten in the all-bodies form of Theorem H (NOTE-ALLBODIES-HALF.md) and with the coupling
inequality P <= t w + 2A inside every cell charge (Lemma F of NOTE-ARM13A3-COUPLED.md and its per-sub-interval
form, Lemma F2 of NOTE-ARM13C.md). No symmetry and no position of the top point is assumed: a floor from this
programme is a lower bound on min J_inf over EVERY admissible body.

State at node t_k = k/N (N even, K = N/2, t_K = 1/2): (j, b, s) as in arm13b_dp.py.
  k <= K: j fine area bin of A(t_k), b bin of the centred inradius rho_0(t_k), s slope-bound index (Lemma S).
  k >  K: j as before; b is FROZEN at the bin of rho_0(1/2) (used only as the anchor (1/2, r_(b-1))); s is
          collapsed to 0 at node K (forgetting information can only lower the value).
Cells below 1/2: the arm 13b charge with the Theorem H frame (mask r_b >= 1 - 2 t_k, lower chord to (1/2, 0)).
Cells above 1/2: the Jensen charge (law rounded to a point mass at or above the mean 2A/P), anchors (0, 1) and
(1/2, r_(b-1)), no inradius information about the slice itself.
Every cell charge is the best, over pairs (kappa, lambda, mode), of
  k'(kappa, lambda, mode) * Dsel + G_k(b, s, jc(j); kappa, lambda, mode)
with k' = kappa - lambda t_(k+1) (mode 0, Lemma F) or kappa - lambda (mode 1, Lemma F2).

The programme keeps back-pointers (int16) instead of the cell tables, so the hardest path is recovered exactly
and its cell charges are recomputed and summed as a consistency gate (L3).

Rigour: as lemma_b.py and arm13b_dp.py, a float computation with written relative and absolute margins, not
interval arithmetic.

Usage: python arm13c_dp.py OUT_DIR [A] [B] [quick]      (numpy; config A about 0.5-1 h, B about 1-2 h)
"""
import json
import math
import os
import sys
import time

import numpy as np

import lemma_b as L
import arm13b_dp as B

PI = math.pi
FM, ABS_M, TOL, INF = B.FM, B.ABS_M, B.TOL, B.INF
HALF = 0.5
RECORD_HI = B.RECORD_HI
OLD_FLOOR = B.OLD_FLOOR
LAMBDAS = [0.0, 0.15, 0.4, 0.8, 1.5]       # every lambda >= 0 gives a valid bound (Lemmas F and F2)

CONFIGS = {
    "A": dict(B.CONFIGS["A"]),             # N=12, R=144, 768/48 area bins, 48 P-intervals, 3 sub, 40 quad
    "B": dict(B.CONFIGS["B"]),             # N=16, R=192, 768/48 area bins, 64 P-intervals, 3 sub, 40 quad
    "quick": dict(B.CONFIGS["quick"]),     # N=4 (tests)
}
PLAN = ["A", "B"]


def make_pairs(nK, lambdas):
    """(kappa index, lambda, mode) triples: lambda = 0 once (mode 0, the arm 13b charge), every positive lambda
    in both modes."""
    pk, pl, pm = [], [], []
    for i in range(nK):
        pk.append(i)
        pl.append(0.0)
        pm.append(0)
        for lam in lambdas:
            if lam > 0.0:
                for mode in (0, 1):
                    pk.append(i)
                    pl.append(float(lam))
                    pm.append(mode)
    return np.array(pk, dtype=int), np.array(pl, dtype=float), np.array(pm, dtype=int)


class GridH(B.Grid):
    """arm13b_dp.Grid plus the half-height node K and the (kappa, lambda, mode) pairs."""

    def __init__(self, cfg, kappas=None, sig=None, lambdas=None, build_laws=True):
        if cfg["N"] % 2 != 0 or cfg["N"] < 2:
            raise ValueError("N must be even so that t = 1/2 is a node")
        B.Grid.__init__(self, cfg, kappas=kappas, sig=sig, build_laws=build_laws)
        self.K = self.N // 2
        if float(self.t[self.K]) != HALF:
            raise ValueError("t_K is not exactly 1/2")
        self.lambdas = list(lambdas if lambdas is not None else LAMBDAS)
        if any(x < 0.0 for x in self.lambdas):
            raise ValueError("lambda must be >= 0")
        self.pk, self.pl, self.pm = make_pairs(self.nK, self.lambdas)
        self.nPair = len(self.pk)


def lam_sub(G, tb):
    """The multiplier used on a sub-interval ending at tb: lambda (mode 0) or lambda / tb (mode 1)."""
    return np.where(G.pm == 0, G.pl, G.pl / tb)


def kprime(G, k):
    """Coefficient of the cell's area drop: kappa - lambda t_(k+1) (mode 0) or kappa - lambda (mode 1)."""
    t1 = float(G.t[k + 1])
    kap = G.kappas[G.pk]
    return np.where(G.pm == 0, kap - G.pl * t1, kap - G.pl)


# --------------------------------------------------------------------------------------------- Theorem H frame
def cell_frame_h(G, k, b):
    """(rl, rh, anchors, rho_lo, inner). Below 1/2 (inner): the arm 13b frame with the chord to (1/2, 0) and
    rho_0 >= 1 - 2t. Above 1/2: b is the bin of rho_0(1/2); anchors (0, 1) and (1/2, r_(b-1)); no inradius."""
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    if k < G.K:
        rl, rh = B.rho_eff(G, k, b)
        anchors = [(0.0, 1.0)]
        if k >= 1:
            anchors.append((t0, rl))
        if t1 < HALF:
            rho_lo = max(rl * (HALF - t1) / (HALF - t0), 1.0 - 2.0 * t1) * (1.0 - 1e-12)
        else:
            rho_lo = 0.0
        return rl, rh, anchors, rho_lo, True
    rl, rh = B.rho_eff(G, G.K, b)
    return rl, rh, [(0.0, 1.0), (HALF, rl)], 0.0, False


def state_mask_h(G, k):
    """Necessary conditions on a state at node k, 1 <= k < N. All nodes: A(t_k) >= pi (1 - t_k)^2 (true for every
    body). Nodes k <= K also: pi rho^2 <= A and rho_0 >= 1 - 2 t_k (Lemma H). Above K, b is frozen."""
    tk = float(G.t[k])
    okA = G.a * (1.0 + TOL) >= PI * (1.0 - tk) ** 2
    if k <= G.K:
        okR = G.rlo[None, :] <= np.sqrt(G.a[:, None] / PI) * (1.0 + TOL) + 1e-15
        okC = G.rhi * (1.0 + TOL) + 1e-15 >= 1.0 - 2.0 * tk
        return okA[:, None] & okR & okC[None, :]
    return np.repeat(okA[:, None], G.R + 1, axis=1)


def rho_moves_h(G, k, b):
    """As arm13b_dp.rho_moves, with the lower chord to (1/2, 0) instead of (1, 0). From node K on, the bin and the
    slope index are frozen: the only move is (b, 0, nS - 1), which keeps s."""
    if k >= G.K:
        return [(b, 0, G.nS - 1)]
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    dt = t1 - t0
    rl, rh = B.rho_eff(G, k, b)
    out = []
    for c in range(0, min(b, G.R) + 1):
        if t1 < HALF and G.rhi[c] < rl * (HALF - t1) / (HALF - t0) * (1.0 - TOL) - 1e-15:
            continue
        lim = (rh - G.rlo[c]) / dt
        smax = int(np.searchsorted(G.sig, lim * (1.0 + TOL) + 1e-12, side="right") - 1)
        if smax < 0:
            continue
        x = max((rl - G.rhi[c]) / dt, (1.0 - G.rhi[c]) / t1, 0.0)
        out.append((c, G.sidx(x), smax))
    return out


# --------------------------------------------------------------------------------------------- cell charges
def g_cell_h(G, k, b, s, m, sub):
    """One sub-interval: array over pairs of min over P-intervals of
    [Phi_i + c P_sel(i) - 2 lam_sub A_hi], c = psi_kappa(0) + lam_sub, minus an absolute float margin;
    None if no P-interval can hold a level."""
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    rl, rh, anchors, rho_lo, inner = cell_frame_h(G, k, b)
    ta = t0 + (t1 - t0) * sub / G.n_sub
    tb = t0 + (t1 - t0) * (sub + 1) / G.n_sub
    r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
    if inner:
        rho_up = max(rh - float(G.sig[s]) * (ta - t0), L.RHO_FLOOR)
    else:
        rho_up = 1.0                       # Jensen: the law becomes a point mass at or above the mean
    gu = int(G.qup(rho_up))
    A_hi = float(G.ac[m])
    A_lo = float(G.ac[m - 1]) * r2 * (1.0 - 1e-12)
    allowed = B.p_allowed(G, A_hi, A_lo, rho_lo)
    allowed &= ~(G.Mt[gu, 1:] * (1.0 + 1e-9) < 2.0 * A_lo)          # Lemma C
    idx = np.nonzero(allowed)[0]
    if idx.size == 0:
        return None
    Pi = G.Pg[idx]
    Pn = G.Pg[idx + 1]
    rp = np.where(Pi > 0.0, np.minimum(rho_up, 2.0 * A_hi / np.where(Pi > 0.0, Pi, 1.0)), rho_up)
    gl = G.qup(rp)
    H = G.LH[m, idx, gl, :]
    M = G.LM[m, idx, gl, :]
    gam = B.gamma_vec(H, tb, anchors)[:, :, None]
    v, mg = B.psi_vec(G.kappas[None, None, :], gam)
    phi = (v * M[:, :, None]).sum(axis=1)
    phm = (mg * M[:, :, None]).sum(axis=1)
    phi = np.maximum(phi * (1.0 - FM) - ABS_M * phm, 0.0)                # (ni, nK)
    lam = lam_sub(G, tb)                                                 # (nPair,)
    c = G.p0k[G.pk] + lam
    Psel = np.where(c[None, :] >= 0.0, Pi[:, None], Pn[:, None])          # (ni, nPair)
    ph = phi[:, G.pk]
    val = ph + c[None, :] * Psel - 2.0 * lam[None, :] * A_hi
    size = np.abs(ph) + np.abs(c)[None, :] * Psel + 2.0 * lam[None, :] * A_hi
    return val.min(axis=0) - ABS_M * size.max(axis=0)


def g_table_h(G, k, need):
    """Gk[b, s, m, p]: the area-free part of the cell-k charge for pair p; inf where no body is admitted. Only
    (b, s) with need[b, s] are computed; m = 0 (the body is gone) is 0."""
    Gk = np.full((G.R + 1, G.nS, G.nAc + 1, G.nPair), INF)
    Gk[:, :, 0, :] = 0.0
    t0, t1 = float(G.t[k]), float(G.t[k + 1])
    delta = (t1 - t0) / G.n_sub
    bb, ss = np.nonzero(need)
    for b, s in zip(bb.tolist(), ss.tolist()):
        for m in range(1, G.nAc + 1):
            acc = np.zeros(G.nPair)
            mag = np.zeros(G.nPair)
            ok = True
            for sub in range(G.n_sub):
                Ls = g_cell_h(G, k, b, s, m, sub)
                if Ls is None:
                    ok = False
                    break
                acc += delta * Ls
                mag += delta * np.abs(Ls)
            if ok:
                Gk[b, s, m, :] = acc - FM * mag
    return Gk


def etab_h(G, Gbs, Dlo, Dhi, kp, with_arg=False, chunk=8):
    """E[m, d] = max over pairs of [k' Dsel(d) + Gbs[m, p]] minus the float margin; optionally the best pair."""
    Gbs = np.asarray(Gbs, dtype=float)
    D = np.where(kp[:, None] >= 0.0, Dlo[None, :], Dhi[None, :])          # (nPair, nD)
    lin = kp[:, None] * D
    alin = np.abs(lin)
    GT = Gbs.T                                                              # (nPair, nm)
    aG = np.abs(np.where(np.isfinite(GT), GT, 0.0))
    nm, nD = GT.shape[1], D.shape[1]
    best = np.empty((nm, nD))
    arg = np.empty((nm, nD), dtype=np.int64) if with_arg else None
    for m0 in range(0, nm, chunk):
        m1 = min(nm, m0 + chunk)
        tot = lin[:, None, :] + GT[:, m0:m1, None]
        tot -= FM * (alin[:, None, :] + aG[:, m0:m1, None])
        best[m0:m1] = tot.max(axis=0)
        if with_arg:
            arg[m0:m1] = tot.argmax(axis=0)
    return (best, arg) if with_arg else best


# --------------------------------------------------------------------------------------------- known bodies
def _oblique(e):
    return {"A": lambda t: PI * (1.0 - t) ** 2, "rho": lambda t: 1.0 - (1.0 + e) * t,
            "cell": lambda t0, t1: PI * (1.0 + 1.5 * e * e) * ((1 - t0) ** 2 - (1 - t1) ** 2),
            "total": PI * (1.0 + 1.5 * e * e)}


BODIES_H = dict(B.BODIES)
BODIES_H["oblique_cone_e050"] = _oblique(0.5)      # apex over a point at distance 1/2 from the centre
BODIES_H["oblique_cone_e100"] = _oblique(1.0)      # apex over the rim: rho_0(1/2) = 0, not in class C0


def body_index_h(G, name):
    """Index path of a known body in the Theorem H programme, and every test it fails (a failure would expose an
    unsound test). rho is used only at nodes t <= 1/2."""
    bd = BODIES_H[name]
    js = [G.area_bin(min(bd["A"](float(x)), B.A_TOP)) for x in G.t]
    js[0], js[-1] = G.nA, 0
    bs = [G.R] + [G.rho_bin(max(bd["rho"](float(x)), 0.0)) for x in G.t[1:G.K + 1]]
    bs += [bs[G.K]] * (G.N - G.K)
    ss = [0]
    bad = []
    for k in range(G.N):
        j, jn, b, c, s = js[k], js[k + 1], bs[k], bs[k + 1], ss[k]
        if 1 <= k and not state_mask_h(G, k)[j, b]:
            bad.append("state %d" % k)
        if jn > j:
            bad.append("area up %d" % k)
        mv = [x for x in rho_moves_h(G, k, b) if x[0] == c]
        if not mv or s > mv[0][2]:
            bad.append("rho move %d" % k)
            ss.append(s)
        else:
            ss.append(max(s, mv[0][1]))
        if k + 1 == G.K:
            ss[-1] = 0
    return {"js": js, "bs": bs, "ss": ss, "bad": bad}


# --------------------------------------------------------------------------------------------- the programme
def _upd(Vn, PJ, PB, PS, c, s_lo, s_hi, vals, js, b, ss):
    """Vn[:, c, s_lo:s_hi+1] = min(., vals) with back-pointers (j, b, s) of the predecessor."""
    sl = slice(s_lo, s_hi + 1)
    cur = Vn[:, c, sl]
    better = vals < cur
    if not better.any():
        return
    Vn[:, c, sl] = np.where(better, vals, cur)
    PJ[:, c, sl] = np.where(better, js, PJ[:, c, sl])
    PB[:, c, sl] = np.where(better, b, PB[:, c, sl])
    PS[:, c, sl] = np.where(better, ss, PS[:, c, sl])


def run_dp_h(G, log=None, bodies=None):
    """Forward programme with back-pointers. Returns (result dict, final V, pointers)."""
    nA, R, nS = G.nA, G.R, G.nS
    Dlo, Dhi = B.dsel(G)
    jj = np.arange(nA + 1)
    DD = jj[:, None] - jj[None, :]
    neg = DD < 0
    DDc = np.where(neg, 0, DD)
    JC = G.jc[:, None]
    cols = np.arange(nA + 1)
    V = np.full((nA + 1, R + 1, nS), INF)
    V[nA, R, 0] = 0.0
    ptrs = []
    bodies = bodies or {}
    bcharge = {n: [] for n in bodies}
    for k in range(G.N):
        t_g = time.time()
        need = np.isfinite(V).any(axis=0)
        for n, bi in bodies.items():
            need[bi["bs"][k], bi["ss"][k]] = True
        Gk = g_table_h(G, k, need)
        t_g = time.time() - t_g
        kp = kprime(G, k)
        for n, bi in bodies.items():
            j, jn, b, s = bi["js"][k], bi["js"][k + 1], bi["bs"][k], bi["ss"][k]
            e = float(etab_h(G, Gk[b, s], Dlo, Dhi, kp)[G.jc[j], j - jn]) if jn <= j else INF
            bcharge[n].append(e)
        Vn = np.full((nA + 1, R + 1, nS), INF)
        PJ = np.full(Vn.shape, -1, dtype=np.int16)
        PB = np.full(Vn.shape, -1, dtype=np.int16)
        PS = np.full(Vn.shape, -1, dtype=np.int16)
        for b in range(R + 1):
            if not np.isfinite(V[:, b, :]).any():
                continue
            Y = np.full((nA + 1, nS), INF)
            YJ = np.zeros((nA + 1, nS), dtype=np.int64)
            for s in range(nS):
                col = V[:, b, s]
                rows = np.nonzero(np.isfinite(col))[0]
                if rows.size == 0:
                    continue
                E = etab_h(G, Gk[b, s], Dlo, Dhi, kp)
                Mx = col[rows][:, None] + E[JC[rows], DDc[rows]]
                Mx[neg[rows]] = INF
                am = Mx.argmin(axis=0)
                Y[:, s] = Mx[am, cols]
                YJ[:, s] = rows[am]
            PY = Y.copy()
            PYS = np.zeros((nA + 1, nS), dtype=np.int64)
            for s in range(1, nS):
                keep = PY[:, s - 1] <= Y[:, s]
                PY[:, s] = np.where(keep, PY[:, s - 1], Y[:, s])
                PYS[:, s] = np.where(keep, PYS[:, s - 1], s)
            for c, q, smax in rho_moves_h(G, k, b):
                if q <= smax:
                    src = PYS[:, q]
                    _upd(Vn, PJ, PB, PS, c, q, q, PY[:, q:q + 1], YJ[cols, src][:, None], b, src[:, None])
                    if smax > q:
                        _upd(Vn, PJ, PB, PS, c, q + 1, smax, Y[:, q + 1:smax + 1], YJ[:, q + 1:smax + 1], b,
                             np.arange(q + 1, smax + 1)[None, :])
                else:
                    src = PYS[:, smax]
                    _upd(Vn, PJ, PB, PS, c, q, q, PY[:, smax:smax + 1], YJ[cols, src][:, None], b, src[:, None])
        if k + 1 < G.N:
            Vn[~state_mask_h(G, k + 1), :] = INF
        else:
            Vn[1:, :, :] = INF
        if k + 1 == G.K:                     # forget the slope index at 1/2 (it is never used above)
            sb = np.argmin(Vn, axis=2)[:, :, None]
            v0 = np.take_along_axis(Vn, sb, axis=2)
            pj0 = np.take_along_axis(PJ, sb, axis=2)
            pb0 = np.take_along_axis(PB, sb, axis=2)
            ps0 = np.take_along_axis(PS, sb, axis=2)
            Vn = np.full(Vn.shape, INF)
            Vn[:, :, 0:1] = v0
            PJ = np.full(PJ.shape, -1, dtype=np.int16)
            PB = np.full(PB.shape, -1, dtype=np.int16)
            PS = np.full(PS.shape, -1, dtype=np.int16)
            PJ[:, :, 0:1] = pj0
            PB[:, :, 0:1] = pb0
            PS[:, :, 0:1] = ps0
        ptrs.append((PJ, PB, PS))
        V = Vn
        Gk = None                            # free the cell table before the next one is built (memory)
        if log:
            fin = V[np.isfinite(V)]
            log("STEP k=%d g_seconds=%.1f need=%d states_finite=%d min=%.9f" %
                (k, t_g, int(need.sum()), fin.size, float(fin.min()) if fin.size else INF))
    value = float(np.min(V[0]))
    floor = value - 1e-9 * (1.0 + abs(value))
    return {"value": value, "floor": floor, "body_charges": bcharge}, V, ptrs


def backtrack_h(G, V_end, ptrs):
    """The programme's own optimal index path [(k, j, b, s)], k = 0..N, from the back-pointers."""
    flat = int(np.argmin(V_end[0]))
    b, s = np.unravel_index(flat, V_end[0].shape)
    j, b, s = 0, int(b), int(s)
    nodes = [(G.N, j, b, s)]
    for k in range(G.N - 1, -1, -1):
        PJ, PB, PS = ptrs[k]
        jp, bp, sp = int(PJ[j, b, s]), int(PB[j, b, s]), int(PS[j, b, s])
        if jp < 0:
            break
        nodes.append((k, jp, bp, sp))
        j, b, s = jp, bp, sp
    nodes.reverse()
    return nodes


def path_details(G, nodes):
    """Recompute each cell's charge along an index path (fresh tables for that state only) and its best pair."""
    Dlo, Dhi = B.dsel(G)
    out = []
    total = 0.0
    for i in range(len(nodes) - 1):
        k, j, b, s = nodes[i]
        jn = nodes[i + 1][1]
        need = np.zeros((G.R + 1, G.nS), dtype=bool)
        need[b, s] = True
        Gk = g_table_h(G, k, need)
        E, arg = etab_h(G, Gk[b, s], Dlo, Dhi, kprime(G, k), with_arg=True)
        e = float(E[G.jc[j], j - jn])
        p = int(arg[G.jc[j], j - jn])
        total += e
        out.append({"k": k, "t": float(G.t[k]), "A_bin": [float(G.a[j - 1]) if j > 0 else 0.0, float(G.a[j])],
                    "rho_bin": [float(G.rlo[b]), float(G.rhi[b])] if k > 0 else [1.0, 1.0],
                    "rho_meaning": "rho_0(t_k)" if k <= G.K else "rho_0(1/2) (frozen)",
                    "slope_bound": float(G.sig[s]), "cell_charge": e,
                    "kappa": float(G.kappas[G.pk[p]]), "lambda": float(G.pl[p]), "mode": int(G.pm[p])})
    return out, total


# --------------------------------------------------------------------------------------------- main
def run_config_h(tag, cfg, log):
    t_start = time.time()
    G = GridH(cfg)
    log("LAWS %s built seconds=%.0f pairs=%d" % (tag, time.time() - t_start, G.nPair))
    bidx = {n: body_index_h(G, n) for n in BODIES_H}
    res, V_end, ptrs = run_dp_h(G, log=log, bodies=bidx)
    nodes = backtrack_h(G, V_end, ptrs)
    path, path_total = path_details(G, nodes)
    bodies = {}
    for n, bi in bidx.items():
        ch = res["body_charges"][n]
        cells = [{"k": k, "charge": ch[k], "truth": BODIES_H[n]["cell"](float(G.t[k]), float(G.t[k + 1]))}
                 for k in range(G.N)]
        bodies[n] = {"feasible": not bi["bad"], "infeasible_steps": bi["bad"], "charge": float(sum(ch)),
                     "truth": BODIES_H[n]["total"], "max_cell_excess": max(c["charge"] - c["truth"] for c in cells),
                     "cells": cells}
    return {"config": cfg, "kappas": list(map(float, G.kappas)), "sig": list(map(float, G.sig)),
            "lambdas": G.lambdas, "pairs": G.nPair, "value": res["value"], "floor": res["floor"],
            "seconds": time.time() - t_start, "path_nodes": [list(x) for x in nodes], "path_complete":
            len(nodes) == G.N + 1, "path_total": path_total, "path": path, "bodies": bodies}


def summarise(allres):
    gates = {}
    for tag, r in sorted(allres.items()):
        gates["L1_%s_bodies_feasible_and_cells_below_truth" % tag] = all(
            bp["feasible"] and bp["max_cell_excess"] <= 1e-9 for bp in r["bodies"].values())
        gates["L2_%s_floor_below_body_charges_and_record" % tag] = (
            r["floor"] <= min(bp["charge"] for bp in r["bodies"].values()) + 1e-9 and r["floor"] <= RECORD_HI)
        gates["L3_%s_path_complete_and_sums_to_value" % tag] = bool(
            r["path_complete"] and abs(r["path_total"] - r["value"]) <= 1e-9 * (1.0 + abs(r["value"])))
    preds = {}
    if "A" in allres:
        a = allres["A"]
        preds["P13c_1_A_floor_in_1_05_1_40"] = 1.05 <= a["floor"] <= 1.40
        preds["P13c_3_A_floor_below_1_4179"] = a["floor"] < OLD_FLOOR
        preds["P13c_5_A_hull_charge_above_pi_over_2"] = a["bodies"]["hull"]["charge"] > PI / 2.0
    if "B" in allres:
        preds["P13c_4_B_floor_below_1_4179"] = allres["B"]["floor"] < OLD_FLOOR
    if "A" in allres and "B" in allres:
        preds["P13c_2_B_above_A"] = allres["B"]["floor"] > allres["A"]["floor"]
    return {"floors": {t: allres[t]["floor"] for t in sorted(allres)},
            "hull_charges": {t: allres[t]["bodies"]["hull"]["charge"] for t in sorted(allres)},
            "gates": gates, "predictions": preds, "old_floor": OLD_FLOOR, "pi_over_2": PI / 2.0,
            "record": RECORD_HI}


def main(argv):
    out_dir = argv[1] if len(argv) > 1 else "arm13c_out"
    tags = [a for a in argv[2:] if a in CONFIGS] or PLAN
    os.makedirs(out_dir, exist_ok=True)

    def log(msg):
        print(msg)
        sys.stdout.flush()

    for tag in tags:
        r = run_config_h(tag, CONFIGS[tag], log)
        with open(os.path.join(out_dir, "arm13c_%s.json" % tag), "w") as fh:
            json.dump(r, fh, indent=1)
        for n, bp in r["bodies"].items():
            log("BODY %s %s feasible=%s charge=%.9f truth=%.9f max_cell_excess=%.3e" %
                (tag, n, bp["feasible"], bp["charge"], bp["truth"], bp["max_cell_excess"]))
        for c in r["path"]:
            log("PATH %s k=%d A_bin=[%.4f,%.4f] rho_bin=[%.4f,%.4f] slope=%.2f charge=%.6f kappa=%g lambda=%g "
                "mode=%d" % (tag, c["k"], c["A_bin"][0], c["A_bin"][1], c["rho_bin"][0], c["rho_bin"][1],
                             c["slope_bound"], c["cell_charge"], c["kappa"], c["lambda"], c["mode"]))
        cfg = r["config"]
        log("RUN %s N=%d R=%d nA=%d nAc=%d nP=%d n_sub=%d nq=%d pairs=%d floor=%.9f path_total=%.9f seconds=%.0f" %
            (tag, cfg["N"], cfg["R"], cfg["nAc"] * cfg["mult"], cfg["nAc"], cfg["nP"], cfg["n_sub"], cfg["nq"],
             r["pairs"], r["floor"], r["path_total"], r["seconds"]))
    allres = {}
    for tag in CONFIGS:
        p = os.path.join(out_dir, "arm13c_%s.json" % tag)
        if os.path.exists(p):
            with open(p) as fh:
                allres[tag] = json.load(fh)
    summary = summarise(allres)
    with open(os.path.join(out_dir, "arm13c_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    log("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(summary["gates"].values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
