#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13b_dp.py (PREREG-ARM13B.md). No hand-guessed numeric thresholds: every comparison is against an
independent computation (scalar reference, brute force) or against a proved inequality (charge <= truth)."""
import math
import random
import unittest

import numpy as np

import lemma_b as L
import arm13b_dp as B

TINY = {"N": 3, "R": 6, "nAc": 3, "mult": 2, "nP": 6, "n_sub": 1, "nq": 6}


def g_cell_ref(G, k, b, s, m, sub):
    """Scalar reference for arm13b_dp.g_cell, written from NOTE-ARM13B-DP.md with lemma_b's own functions."""
    N, R = G.N, G.R
    t0, t1 = k / float(N), (k + 1) / float(N)
    if k == 0:
        rl, rh = 1.0, 1.0
    else:
        rl, rh = ((b - 1) / float(R) if b > 0 else 0.0), b / float(R)
    anchors = [(0.0, 1.0)] + ([(t0, rl)] if k >= 1 else [])
    rho_lo = max(rl * (1.0 - t1) / (1.0 - t0), 1.0 - t1) * (1.0 - 1e-12) if k + 1 < N else 0.0
    ta = t0 + (t1 - t0) * sub / G.n_sub
    tb = t0 + (t1 - t0) * (sub + 1) / G.n_sub
    r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
    rho_up = max(rh - float(G.sig[s]) * (ta - t0), L.RHO_FLOOR)
    rs = [float(x) for x in G.r]

    def up(x):
        for g, rg in enumerate(rs):
            if rg >= x:
                return g
        return R

    gu = up(rho_up)
    A_hi = float(G.ac[m])
    A_lo = float(G.ac[m - 1]) * r2 * (1.0 - 1e-12)
    Pmin = max(2.0 * math.pi * rho_lo, 2.0 * math.sqrt(math.pi * A_lo)) * (1.0 - 1e-12)
    Pmax = min(4.0 + 2.0 * A_hi, 2.0 * math.pi) * (1.0 + 1e-12)
    if rho_lo > 0.0:
        Pmax = min(Pmax, 2.0 * A_hi / rho_lo * (1.0 + 1e-12))
    gam = L.gamma_fn(tb, anchors)
    best = None
    for i in range(G.nP):
        P_i, P_n = float(G.Pg[i]), float(G.Pg[i + 1])
        if not (P_n >= Pmin and P_i <= Pmax):
            continue
        if float(G.Mt[gu, i + 1]) * (1.0 + 1e-9) < 2.0 * A_lo:
            continue
        rp = rho_up if P_i <= 0.0 else min(rho_up, 2.0 * A_hi / P_i)
        g = up(rp)
        nodes = [] if P_i <= 0.0 else L.Law(A_hi, P_i, max(rs[g], L.RHO_FLOOR)).nodes(G.nq, "lower")
        vals = []
        for kappa in G.kappas:
            kappa = float(kappa)
            p0 = L.psi(kappa, 0.0)
            ssum, mag = 0.0, 0.0
            for hh, mm in nodes:
                x = gam(hh)
                ssum += (L.psi(kappa, x) - p0) * mm
                mag += (x ** 3 + abs(kappa) * x + abs(p0)) * mm
            phi = max(ssum * (1.0 - B.FM) - B.ABS_M * mag, 0.0)
            vals.append(phi + p0 * P_n)
        best = vals if best is None else [min(u, v) for u, v in zip(best, vals)]
    return best


class TestCellCharge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.G = B.Grid(B.CONFIGS["quick"])

    def test_grid_consistency(self):
        G = self.G
        self.assertTrue(G.a[-2] < math.pi <= G.a[-1])
        for m in range(G.nAc + 1):
            self.assertEqual(G.ac[m], G.a[m * G.mult])
        for j in range(G.nA + 1):
            self.assertTrue(G.ac[G.jc[j]] >= G.a[j])
            if j > 0:
                self.assertTrue(G.ac[G.jc[j] - 1] <= G.a[j - 1])

    def test_vectorised_matches_scalar_reference(self):
        G = self.G
        rnd = random.Random(13)
        checked = 0
        for _ in range(60):
            k = rnd.randrange(G.N)
            b = G.R if k == 0 else rnd.randrange(G.R + 1)
            s = 0 if k == 0 else rnd.randrange(G.nS)
            m = rnd.randrange(1, G.nAc + 1)
            sub = rnd.randrange(G.n_sub)
            v = B.g_cell(G, k, b, s, m, sub)
            r = g_cell_ref(G, k, b, s, m, sub)
            self.assertEqual(v is None, r is None)
            if v is None:
                continue
            checked += 1
            for x, y in zip(v, r):
                self.assertLessEqual(abs(x - y), 1e-9 * (1.0 + abs(y)))
        self.assertGreater(checked, 10)


class TestSlopeLemma(unittest.TestCase):
    def test_random_concave_profiles(self):
        """Lemma S: along the index path of any concave nonincreasing rho with rho(0) = 1 and rho >= 1 - t, every
        rho move is admitted and SIG[s_k] <= |rho'(t_k+)|."""
        G = B.Grid(B.CONFIGS["quick"], build_laws=False)
        rnd = random.Random(7)
        for _ in range(300):
            lines = [(1.0, rnd.uniform(0.0, 1.0))]
            for _ in range(rnd.randrange(0, 4)):
                c = rnd.uniform(1.0, 3.0)
                lines.append((c, rnd.uniform(0.0, c)))

            def rho(t):
                return min(c - a * t for c, a in lines)

            def dright(t):
                v = rho(t)
                return max(a for c, a in lines if abs((c - a * t) - v) <= 1e-12)

            s = 0
            b = G.R
            for k in range(G.N):
                tn = float(G.t[k + 1])
                c = G.rho_bin(max(rho(tn), 0.0))
                mv = [x for x in B.rho_moves(G, k, b) if x[0] == c]
                self.assertTrue(mv, "move %d not admitted" % k)
                self.assertLessEqual(s, mv[0][2])
                s = max(s, mv[0][1])
                if k + 1 < G.N:
                    self.assertLessEqual(G.sig[s], dright(tn) + 1e-12)
                    self.assertTrue(B.state_mask(G, k + 1)[G.nA, c])   # rho part of the mask (A = pi bin)
                b = c


class TestProgramme(unittest.TestCase):
    def test_bruteforce_tiny(self):
        """The vectorised programme equals an explicit enumeration of every admitted index path (full tables)."""
        G = B.Grid(TINY)
        Dlo, Dhi = B.dsel(G)
        full = np.ones((G.R + 1, G.nS), dtype=bool)
        tabs = [B.g_table(G, k, full) for k in range(G.N)]
        best = math.inf
        states = {(G.nA, G.R, 0): 0.0}
        for k in range(G.N):
            nxt = {}
            for (j, b, s), v in states.items():
                E = B.etab(G, tabs[k][b, s], Dlo, Dhi)
                for c, q, smax in B.rho_moves(G, k, b):
                    if s > smax:
                        continue
                    sn = max(s, q)
                    for jn in range(0, j + 1):
                        if k + 1 < G.N and not B.state_mask(G, k + 1)[jn, c]:
                            continue
                        if k + 1 == G.N and jn != 0:
                            continue
                        tot = v + float(E[G.jc[j], j - jn])
                        key = (jn, c, sn)
                        if tot < nxt.get(key, math.inf):
                            nxt[key] = tot
            states = nxt
        best = min(states.values()) if states else math.inf
        res, _, _ = B.run_dp(G)
        if math.isinf(best):
            self.assertTrue(math.isinf(res["value"]))
        else:
            self.assertLessEqual(abs(res["value"] - best), 1e-12 * (1.0 + abs(best)))

    def test_known_bodies_quick(self):
        """Cone, hull (ceiling path) and radial optimum: feasible, every cell charge <= true cell drag, and the
        floor <= each body's total charge."""
        G = B.Grid(B.CONFIGS["quick"])
        bidx = {n: B.body_index(G, n) for n in B.BODIES}
        for n, bi in bidx.items():
            self.assertEqual(bi["bad"], [], n)
        res, _, _ = B.run_dp(G, bodies=bidx)
        for n in B.BODIES:
            ch = res["body_charges"][n]
            for k in range(G.N):
                truth = B.BODIES[n]["cell"](float(G.t[k]), float(G.t[k + 1]))
                self.assertTrue(math.isfinite(ch[k]), (n, k))
                self.assertLessEqual(ch[k], truth + 1e-9, (n, k))
            self.assertLessEqual(res["floor"], sum(ch) + 1e-9)
        self.assertTrue(math.isfinite(res["floor"]))


if __name__ == "__main__":
    unittest.main()
