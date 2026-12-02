#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13s (PREREG-ARM13S.md, NOTE-ARM13S-SPLIT.md): Lemma 8, the node-split area charge, inside the
three-dimensional inradius programmes of arm 13b (arm13b_dp.py, class C0) and arm 13c (arm13c_dp.py, every
admissible body).

Both programmes charge cell k with  c_p * Dsel(d) + G_k(p)  for the best pair p, where d = j - j' and Dsel is the
worst area drop the two bins allow ((d - 1) h or (d + 1) h). The true drop is d h - phi_k + phi_(k+1) with
phi_k = a_(j_k) - A(t_k) in [0, h). Fixing p per transition at the best pair for the centre drop d h and summing
over cells, the phi terms regroup by node into phi_k (c_(k-1) - c_k), a linear function of phi_k whose minimum over
[0, h] is at an end. One bit per node (phi_k = 0 or h) keeps the programme exact; the state doubles.

The plain programme (the arm 13b / 13c charge, computed by their own etab functions on the same cell tables) runs
alongside; its value must equal theirs. The floor is the larger of the two values (each is a lower bound).

Usage: python arm13s_split.py OUT_DIR VARIANT TAG [TAG ...]     VARIANT in {13b, 13c}; TAG in {A, B, quick}
"""
import json
import math
import os
import sys
import time

import numpy as np

import arm13b_dp as B
import arm13c_dp as C

PI = math.pi
INF = B.INF
FM = B.FM
DM = 1e-12                 # absolute slack per unit |c| on the drop (covers phi_0 < 1e-15 and a_j - a_j' vs d h)
RECORD_HI = B.RECORD_HI
OLD_FLOOR = B.OLD_FLOOR    # 1.4179, the published all-bodies floor (rounded down from 1.417908519)
CHUNK = 8

# Plain values already graded (GRADE-ARM13B.md; dell-results arm13b_results.json "value"): gate M3.
KNOWN_PLAIN = {("13b", "A"): 1.1417869353329575, ("13b", "B"): 1.1784021369354738}


class Variant(object):
    """The hooks of one programme: grid, cell tables, masks, moves, drop coefficients, plain edge table."""

    def __init__(self, name):
        self.name = name
        if name == "13b":
            self.configs = B.CONFIGS
            self.bodies = B.BODIES
            self.body_index = B.body_index
            self.g_table = B.g_table
            self.state_mask = B.state_mask
            self.rho_moves = B.rho_moves
            self.collapse = False
        elif name == "13c":
            self.configs = C.CONFIGS
            self.bodies = C.BODIES_H
            self.body_index = C.body_index_h
            self.g_table = C.g_table_h
            self.state_mask = C.state_mask_h
            self.rho_moves = C.rho_moves_h
            self.collapse = True
        else:
            raise ValueError("variant must be 13b or 13c")

    def make_grid(self, cfg, build_laws=True):
        if self.name == "13b":
            return B.Grid(cfg, build_laws=build_laws)
        return C.GridH(cfg, build_laws=build_laws)

    def coef(self, G, k):
        """c_p: the coefficient of the cell's area drop for every pair p."""
        if self.name == "13b":
            return np.asarray(G.kappas, dtype=float)
        return np.asarray(C.kprime(G, k), dtype=float)

    def etab(self, G, Gbs, Dlo, Dhi, coef):
        """The plain edge table of the original programme (its own function)."""
        if self.name == "13b":
            return B.etab(G, Gbs, Dlo, Dhi)
        return C.etab_h(G, Gbs, Dlo, Dhi, coef)


# --------------------------------------------------------------------------------------------- Lemma 8 charges
def split_args(G, Gbs, coef):
    """arg[m, d]: the pair fixed for a transition with coarse bin m and d = j - j', the best for the centre drop
    d h (margins as the plain table). It depends on the transition only, never on the bits (NOTE-ARM13S-SPLIT.md)."""
    Gbs = np.asarray(Gbs, dtype=float)
    GT = Gbs.T                                                              # (nPair, nm)
    aG = np.abs(np.where(np.isfinite(GT), GT, 0.0))
    nm = GT.shape[1]
    Dc = np.arange(G.nA + 1, dtype=float) * G.h
    lin = coef[:, None] * Dc[None, :]                                       # (nPair, nD)
    alin = np.abs(lin)
    arg = np.zeros((nm, G.nA + 1), dtype=np.int64)
    for m0 in range(0, nm, CHUNK):
        m1 = min(nm, m0 + CHUNK)
        tot = lin[:, None, :] + GT[:, m0:m1, None] - FM * (alin[:, None, :] + aG[:, m0:m1, None])
        arg[m0:m1] = tot.argmax(axis=0)
    return arg


def split_value(G, Gbs, coef, m, p, drop):
    """c_p drop + G[m, p] minus the margins (the cell bound (C) with a fixed pair; drop may be an array)."""
    c = coef[p]
    g = np.asarray(Gbs, dtype=float)[m, p]
    lin = c * drop
    ag = np.abs(np.where(np.isfinite(g), g, 0.0))
    return lin - np.abs(c) * DM + g - FM * (np.abs(lin) + ag)


def split_table(G, Gbs, coef):
    """E2[m, d, delta + 1], delta = beta' - beta in {-1, 0, 1}: the Lemma 8 charge with drop (d + delta) h; and arg."""
    Gbs = np.asarray(Gbs, dtype=float)
    arg = split_args(G, Gbs, coef)
    nm = Gbs.shape[0]
    mm = np.arange(nm)[:, None]
    d = np.arange(G.nA + 1, dtype=float)[None, :]
    out = np.empty((nm, G.nA + 1, 3))
    for i, delta in enumerate((-1, 0, 1)):
        out[:, :, i] = split_value(G, Gbs, coef, mm, arg, (d + delta) * G.h)
    return out, arg


# --------------------------------------------------------------------------------------------- known bodies
def body_paths(G, var):
    """The original programme's index path of each known body, plus its exact areas, drops and phi_k."""
    out = {}
    for n, bd in var.bodies.items():
        bi = dict(var.body_index(G, n))
        A = [PI] + [min(float(bd["A"](float(x))), B.A_TOP) for x in G.t[1:-1]] + [0.0]
        bi["A"] = A
        bi["drops"] = [A[k] - A[k + 1] for k in range(G.N)]
        bi["phi"] = [float(G.a[bi["js"][k]]) - A[k] for k in range(G.N + 1)]
        out[n] = bi
    return out


# --------------------------------------------------------------------------------------------- the programme
def _collapse(X):
    """Forget the slope index (arm 13c at t = 1/2): keep the minimum over s in s = 0."""
    m = X.min(axis=2)
    X[:, :, 0] = m
    X[:, :, 1:] = INF
    return X


def run_split(G, var, log=None, bodies=None):
    """Plain (V over (j, b, s)) and split (W over (j, b, s, beta)) programmes on the same cell tables."""
    nA, R, nS, N = G.nA, G.R, G.nS, G.N
    Dlo, Dhi = B.dsel(G)
    jj = np.arange(nA + 1)
    DD = jj[:, None] - jj[None, :]
    neg = DD < 0
    DDc = np.where(neg, 0, DD)
    JC = G.jc[:, None]
    V = np.full((nA + 1, R + 1, nS), INF)
    V[nA, R, 0] = 0.0
    W = np.full((nA + 1, R + 1, nS, 2), INF)
    W[nA, R, 0, 0] = 0.0
    bodies = bodies or {}
    bplain = {n: [] for n in bodies}
    bsplit = {n: [] for n in bodies}
    node_min = []
    for k in range(N):
        t_g = time.time()
        need = np.isfinite(V).any(axis=0) | np.isfinite(W).any(axis=(0, 3))
        for n, bi in bodies.items():
            need[bi["bs"][k], bi["ss"][k]] = True
        Gk = var.g_table(G, k, need)
        t_g = time.time() - t_g
        coef = var.coef(G, k)
        for n, bi in bodies.items():
            j, jn, b, s = bi["js"][k], bi["js"][k + 1], bi["bs"][k], bi["ss"][k]
            if jn > j:
                bplain[n].append(INF)
                bsplit[n].append(INF)
                continue
            m, d = int(G.jc[j]), j - jn
            bplain[n].append(float(var.etab(G, Gk[b, s], Dlo, Dhi, coef)[m, d]))
            p = int(split_args(G, Gk[b, s], coef)[m, d])
            bsplit[n].append(float(split_value(G, Gk[b, s], coef, m, p, bi["drops"][k])))
        Vn = np.full(V.shape, INF)
        Wn = np.full(W.shape, INF)
        for b in range(R + 1):
            if not (np.isfinite(V[:, b, :]).any() or np.isfinite(W[:, b, :, :]).any()):
                continue
            Y = np.full((nA + 1, nS), INF)
            Z = np.full((nA + 1, nS, 2), INF)
            for s in range(nS):
                Gbs = Gk[b, s]
                col = V[:, b, s]
                rows = np.nonzero(np.isfinite(col))[0]
                if rows.size:
                    E = var.etab(G, Gbs, Dlo, Dhi, coef)
                    Mx = col[rows][:, None] + E[JC[rows], DDc[rows]]
                    Mx[neg[rows]] = INF
                    Y[:, s] = Mx.min(axis=0)
                if np.isfinite(W[:, b, s, :]).any():
                    E2, _ = split_table(G, Gbs, coef)
                    for beta in (0, 1):
                        colw = W[:, b, s, beta]
                        rw = np.nonzero(np.isfinite(colw))[0]
                        if rw.size == 0:
                            continue
                        for beta2 in (0, 1):
                            Mx = colw[rw][:, None] + E2[JC[rw], DDc[rw], beta2 - beta + 1]
                            Mx[neg[rw]] = INF
                            Z[:, s, beta2] = np.minimum(Z[:, s, beta2], Mx.min(axis=0))
            PY = np.minimum.accumulate(Y, axis=1)
            PZ = np.minimum.accumulate(Z, axis=1)
            for c, q, smax in var.rho_moves(G, k, b):
                if q <= smax:
                    Vn[:, c, q] = np.minimum(Vn[:, c, q], PY[:, q])
                    Wn[:, c, q, :] = np.minimum(Wn[:, c, q, :], PZ[:, q, :])
                    if smax > q:
                        Vn[:, c, q + 1:smax + 1] = np.minimum(Vn[:, c, q + 1:smax + 1], Y[:, q + 1:smax + 1])
                        Wn[:, c, q + 1:smax + 1, :] = np.minimum(Wn[:, c, q + 1:smax + 1, :],
                                                                 Z[:, q + 1:smax + 1, :])
                else:
                    Vn[:, c, q] = np.minimum(Vn[:, c, q], PY[:, smax])
                    Wn[:, c, q, :] = np.minimum(Wn[:, c, q, :], PZ[:, smax, :])
        if k + 1 < N:
            bad = ~var.state_mask(G, k + 1)
            Vn[bad] = INF
            Wn[bad] = INF
        else:
            Vn[1:] = INF
            Wn[1:] = INF
        Wn[0, :, :, 1] = INF                      # A = 0 exactly: phi = 0
        if var.collapse and k + 1 == G.K:
            Vn = _collapse(Vn)
            W0 = _collapse(Wn[:, :, :, 0].copy())
            W1 = _collapse(Wn[:, :, :, 1].copy())
            Wn[:, :, :, 0] = W0
            Wn[:, :, :, 1] = W1
        V, W = Vn, Wn
        Gk = None
        fv, fw = V[np.isfinite(V)], W[np.isfinite(W)]
        mv = float(fv.min()) if fv.size else INF
        mw = float(fw.min()) if fw.size else INF
        node_min.append({"k": k + 1, "plain": mv, "split": mw})
        if log:
            log("STEP k=%d g_seconds=%.1f need=%d plain_states=%d split_states=%d min_plain=%.9f min_split=%.9f" %
                (k, t_g, int(need.sum()), fv.size, fw.size, mv, mw))
    vp = float(np.min(V[0]))
    vs = float(np.min(W[0]))
    return {"value_plain": vp, "value_split": vs, "floor_plain": vp - 1e-9 * (1.0 + abs(vp)),
            "floor_split": vs - 1e-9 * (1.0 + abs(vs)), "plain_charges": bplain, "split_charges": bsplit,
            "node_min": node_min}


# --------------------------------------------------------------------------------------------- main
def run_config(var, tag, cfg, log):
    t_start = time.time()
    G = var.make_grid(cfg)
    log("LAWS %s %s built seconds=%.0f" % (var.name, tag, time.time() - t_start))
    bp = body_paths(G, var)
    res = run_split(G, var, log=log, bodies=bp)
    bodies = {}
    for n, bi in bp.items():
        truth = [float(var.bodies[n]["cell"](float(G.t[k]), float(G.t[k + 1]))) for k in range(G.N)]
        pl, sp = res["plain_charges"][n], res["split_charges"][n]
        bodies[n] = {"feasible": not bi["bad"], "infeasible_steps": bi["bad"], "truth": float(var.bodies[n]["total"]),
                     "plain_charge": float(sum(pl)), "split_charge": float(sum(sp)),
                     "max_cell_excess_plain": max(x - y for x, y in zip(pl, truth)),
                     "max_cell_excess_split": max(x - y for x, y in zip(sp, truth)),
                     "phi_ok": bool(0.0 <= bi["phi"][0] < 1e-15 and bi["phi"][-1] == 0.0 and
                                    all(-1e-15 <= x <= G.h * (1.0 + 1e-12) for x in bi["phi"])),
                     "cells": [{"k": k, "plain": pl[k], "split": sp[k], "truth": truth[k], "phi": bi["phi"][k]}
                               for k in range(G.N)]}
    floor = max(res["floor_plain"], res["floor_split"])
    cmax = max(float(np.max(np.abs(var.coef(G, k)))) for k in range(G.N))
    return {"variant": var.name, "tag": tag, "config": cfg, "h": G.h, "margin_tol": margin_tol(G, cmax),
            "value_plain": res["value_plain"],
            "value_split": res["value_split"], "floor_plain": res["floor_plain"], "floor_split": res["floor_split"],
            "floor": floor, "known_plain": KNOWN_PLAIN.get((var.name, tag)), "node_min": res["node_min"],
            "seconds": time.time() - t_start, "bodies": bodies}


def margin_tol(G, cmax):
    """Float-margin slack for comparing the programme's vertex minimum with a body's charge at its exact phi: the
    relative margin FM is taken of |c (d + delta) h| in the programme and of |c drop| for the body, which differ by
    at most FM |c| h per cell."""
    return 1e-9 + FM * cmax * G.h * G.N


def gates_for(r):
    v, t = r["variant"], r["tag"]
    g = {}
    bods = r["bodies"].values()
    g["M1_%s_%s_bodies_feasible_cells_below_truth" % (v, t)] = all(
        b["feasible"] and b["phi_ok"] and b["max_cell_excess_plain"] <= 1e-9 and b["max_cell_excess_split"] <= 1e-9
        for b in bods)
    g["M2_%s_%s_values_below_body_charges_and_record" % (v, t)] = bool(
        r["floor_plain"] <= min(b["plain_charge"] for b in bods) + 1e-9 and
        r["floor_split"] <= min(b["split_charge"] for b in bods) + r["margin_tol"] and
        max(r["floor_plain"], r["floor_split"]) <= RECORD_HI)
    if r["known_plain"] is not None:
        kp = r["known_plain"]
        g["M3_%s_%s_plain_reproduces_graded_value" % (v, t)] = abs(r["value_plain"] - kp) <= 1e-9 * (1.0 + abs(kp))
    return g


def main(argv):
    if len(argv) < 4 or argv[2] not in ("13b", "13c"):
        print("usage: arm13s_split.py OUT_DIR {13b|13c} TAG [TAG ...]")
        return 2
    out_dir, var = argv[1], Variant(argv[2])
    tags = [a for a in argv[3:] if a in var.configs]
    os.makedirs(out_dir, exist_ok=True)

    def log(msg):
        print(msg)
        sys.stdout.flush()

    allres, gates = {}, {}
    for tag in tags:
        r = run_config(var, tag, var.configs[tag], log)
        allres[tag] = r
        with open(os.path.join(out_dir, "arm13s_%s_%s.json" % (var.name, tag)), "w") as fh:
            json.dump(r, fh, indent=1)
        for n, b in r["bodies"].items():
            log("BODY %s %s %s feasible=%s phi_ok=%s plain=%.9f split=%.9f truth=%.9f excess_plain=%.3e "
                "excess_split=%.3e" % (var.name, tag, n, b["feasible"], b["phi_ok"], b["plain_charge"],
                                       b["split_charge"], b["truth"], b["max_cell_excess_plain"],
                                       b["max_cell_excess_split"]))
        log("RUN %s %s value_plain=%.9f value_split=%.9f floor=%.9f gain=%.9f known_plain=%s seconds=%.0f" %
            (var.name, tag, r["value_plain"], r["value_split"], r["floor"], r["value_split"] - r["value_plain"],
             r["known_plain"], r["seconds"]))
        gates.update(gates_for(r))
    summary = {"variant": var.name, "floors": {t: allres[t]["floor"] for t in allres},
               "plain": {t: allres[t]["value_plain"] for t in allres},
               "split": {t: allres[t]["value_split"] for t in allres}, "gates": gates, "old_floor": OLD_FLOOR,
               "pi_over_2": PI / 2.0, "record": RECORD_HI}
    with open(os.path.join(out_dir, "arm13s_%s_summary.json" % var.name), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    log("SUMMARY " + json.dumps(summary, sort_keys=True))
    return 0 if all(gates.values()) else 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
