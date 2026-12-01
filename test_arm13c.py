#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13c_dp.py (PREREG-ARM13C.md). No hand-guessed numeric thresholds: every comparison is against an
independent computation (scalar reference, brute-force enumeration, recomputation along a path) or against a
proved inequality (a known body's cell charge is at most its true drag on the cell)."""
import math
import random
import unittest

import numpy as np

import lemma_b as L
import arm13b_dp as B
import arm13c_dp as C

TINY = {"N": 4, "R": 6, "nAc": 3, "mult": 2, "nP": 6, "n_sub": 2, "nq": 6}


def g_cell_h_ref(G, k, b, s, m, sub):
    """Scalar reference for arm13c_dp.g_cell_h, written from NOTE-ARM13C.md and NOTE-ALLBODIES-HALF.md with
    lemma_b's own functions (loops, no numpy broadcasting)."""
    N, R = G.N, G.R
    K = N // 2
    t0, t1 = k / float(N), (k + 1) / float(N)
    inner = k < K
    if inner:
        if k == 0:
            rl, rh = 1.0, 1.0
        else:
            rl, rh = ((b - 1) / float(R) if b > 0 else 0.0), b / float(R)
        anchors = [(0.0, 1.0)] + ([(t0, rl)] if k >= 1 else [])
        rho_lo = max(rl * (0.5 - t1) / (0.5 - t0), 1.0 - 2.0 * t1) * (1.0 - 1e-12) if t1 < 0.5 else 0.0
    else:
        rl = (b - 1) / float(R) if b > 0 else 0.0
        anchors = [(0.0, 1.0), (0.5, rl)]
        rho_lo = 0.0
    ta = t0 + (t1 - t0) * sub / G.n_sub
    tb = t0 + (t1 - t0) * (sub + 1) / G.n_sub
    r2 = ((1.0 - t1) / (1.0 - t0)) ** 2
    rho_up = max(rh - float(G.sig[s]) * (ta - t0), L.RHO_FLOOR) if inner else 1.0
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
    npair = len(G.pk)
    vmin = [math.inf] * npair
    smax = [0.0] * npair
    any_interval = False
    for i in range(G.nP):
        P_i, P_n = float(G.Pg[i]), float(G.Pg[i + 1])
        if not (P_n >= Pmin and P_i <= Pmax):
            continue
        if float(G.Mt[gu, i + 1]) * (1.0 + 1e-9) < 2.0 * A_lo:
            continue
        any_interval = True
        rp = rho_up if P_i <= 0.0 else min(rho_up, 2.0 * A_hi / P_i)
        g = up(rp)
        nodes = [] if P_i <= 0.0 else L.Law(A_hi, P_i, max(rs[g], L.RHO_FLOOR)).nodes(G.nq, "lower")
        phis = []
        for kappa in G.kappas:
            kappa = float(kappa)
            p0 = L.psi(kappa, 0.0)
            ssum, mag = 0.0, 0.0
            for hh, mm in nodes:
                x = gam(hh)
                ssum += (L.psi(kappa, x) - p0) * mm
                mag += (x ** 3 + abs(kappa) * x + abs(p0)) * mm
            phis.append((max(ssum * (1.0 - B.FM) - B.ABS_M * mag, 0.0), p0))
        for p in range(npair):
            phi, p0 = phis[int(G.pk[p])]
            lam = float(G.pl[p]) if int(G.pm[p]) == 0 else float(G.pl[p]) / tb
            c = p0 + lam
            Psel = P_i if c >= 0.0 else P_n
            val = phi + c * Psel - 2.0 * lam * A_hi
            size = abs(phi) + abs(c) * Psel + 2.0 * lam * A_hi
            vmin[p] = min(vmin[p], val)
            smax[p] = max(smax[p], size)
    if not any_interval:
        return None
    return [v - B.ABS_M * z for v, z in zip(vmin, smax)]


class TestPairs(unittest.TestCase):
    def test_pairs_and_coefficients(self):
        G = C.GridH(C.CONFIGS["quick"], build_laws=False)
        npos = sum(1 for x in C.LAMBDAS if x > 0.0)
        self.assertEqual(G.nPair, G.nK * (1 + 2 * npos))
        for k in range(G.N):
            kp = C.kprime(G, k)
            t1 = (k + 1) / float(G.N)
            for p in range(G.nPair):
                kap, lam, mode = float(G.kappas[G.pk[p]]), float(G.pl[p]), int(G.pm[p])
                want = kap - lam * t1 if mode == 0 else kap - lam
                self.assertEqual(kp[p], want)
                self.assertGreaterEqual(lam, 0.0)


class TestCellCharge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.G = C.GridH(C.CONFIGS["quick"])

    def test_vectorised_matches_scalar_reference(self):
        G = self.G
        rnd = random.Random(1301)
        checked = {"inner": 0, "outer": 0}
        for _ in range(80):
            k = rnd.randrange(G.N)
            b = G.R if k == 0 else rnd.randrange(G.R + 1)
            s = 0 if k == 0 else rnd.randrange(G.nS)
            m = rnd.randrange(1, G.nAc + 1)
            sub = rnd.randrange(G.n_sub)
            v = C.g_cell_h(G, k, b, s, m, sub)
            r = g_cell_h_ref(G, k, b, s, m, sub)
            self.assertEqual(v is None, r is None, (k, b, s, m, sub))
            if v is None:
                continue
            checked["inner" if k < G.K else "outer"] += 1
            self.assertEqual(len(v), len(r))
            for x, y in zip(v, r):
                self.assertLessEqual(abs(x - y), 1e-9 * (1.0 + abs(y)), (k, b, s, m, sub))
        self.assertGreater(checked["inner"], 5)
        self.assertGreater(checked["outer"], 5)

    def test_lambda_zero_column_is_arm13b_charge_on_shared_frames(self):
        """At k = 0 the Theorem H frame and the C0 frame of arm 13b coincide (rho = 1 exactly, rho_lo = 1 - 2 t_1
        versus max(1 - t_1, 1 - t_1)); they differ only in rho_lo. So the lambda = 0 pairs must be at most the arm
        13b charge (a lower rho_lo admits more perimeters), with equality when both allow the same P-intervals."""
        G = self.G
        lam0 = [p for p in range(G.nPair) if G.pl[p] == 0.0]
        for m in range(1, G.nAc + 1):
            for sub in range(G.n_sub):
                v = C.g_cell_h(G, 0, G.R, 0, m, sub)
                w = B.g_cell(G, 0, G.R, 0, m, sub)
                if v is None:
                    self.assertIsNone(w)
                    continue
                if w is None:
                    continue
                for p in lam0:
                    self.assertLessEqual(v[p], w[G.pk[p]] + 1e-12 * (1.0 + abs(w[G.pk[p]])))


class TestSlopeLemmaH(unittest.TestCase):
    def test_random_concave_profiles_below_half(self):
        """Lemma S in the Theorem H frame: for any concave nonincreasing rho on [0, 1/2] with rho(0) = 1 and
        rho(1/2) >= 0, every rho move up to node K is admitted, the slope bound stays below |rho'(t_k+)|, and the
        inradius part of the state mask holds."""
        G = C.GridH(C.CONFIGS["quick"], build_laws=False)
        rnd = random.Random(29)
        for _ in range(400):
            lines = [(1.0, rnd.uniform(0.0, 2.0))]
            for _ in range(rnd.randrange(0, 4)):
                c = rnd.uniform(1.0, 3.0)
                lines.append((c, rnd.uniform(0.0, 2.0 * c)))

            def rho(t):
                return min(c - a * t for c, a in lines)

            def dright(t):
                v = rho(t)
                return max(a for c, a in lines if abs((c - a * t) - v) <= 1e-12)

            s = 0
            b = G.R
            for k in range(G.K):
                tn = float(G.t[k + 1])
                c = G.rho_bin(max(rho(tn), 0.0))
                mv = [x for x in C.rho_moves_h(G, k, b) if x[0] == c]
                self.assertTrue(mv, "move %d not admitted" % k)
                self.assertLessEqual(s, mv[0][2])
                s = max(s, mv[0][1])
                self.assertLessEqual(G.sig[s], dright(tn) + 1e-12)
                self.assertTrue(C.state_mask_h(G, k + 1)[G.nA, c])
                b = c


class TestProgramme(unittest.TestCase):
    def test_bruteforce_tiny(self):
        """The vectorised programme equals an explicit enumeration of every admitted index path (full tables),
        including the frozen inradius above 1/2 and the slope index forgotten at node K."""
        G = C.GridH(TINY)
        Dlo, Dhi = B.dsel(G)
        full = np.ones((G.R + 1, G.nS), dtype=bool)
        tabs = [C.g_table_h(G, k, full) for k in range(G.N)]
        states = {(G.nA, G.R, 0): 0.0}
        for k in range(G.N):
            kp = C.kprime(G, k)
            nxt = {}
            for (j, b, s), v in states.items():
                E = C.etab_h(G, tabs[k][b, s], Dlo, Dhi, kp)
                for c, q, smax in C.rho_moves_h(G, k, b):
                    if s > smax:
                        continue
                    sn = max(s, q)
                    if k + 1 == G.K:
                        sn = 0
                    for jn in range(0, j + 1):
                        if k + 1 < G.N and not C.state_mask_h(G, k + 1)[jn, c]:
                            continue
                        if k + 1 == G.N and jn != 0:
                            continue
                        tot = v + float(E[G.jc[j], j - jn])
                        if not math.isfinite(tot):
                            continue
                        key = (jn, c, sn)
                        if tot < nxt.get(key, math.inf):
                            nxt[key] = tot
            states = nxt
        best = min(states.values()) if states else math.inf
        res, V_end, ptrs = C.run_dp_h(G)
        if math.isinf(best):
            self.assertTrue(math.isinf(res["value"]))
        else:
            self.assertLessEqual(abs(res["value"] - best), 1e-12 * (1.0 + abs(best)))
            nodes = C.backtrack_h(G, V_end, ptrs)
            self.assertEqual(len(nodes), G.N + 1)
            self.assertEqual(tuple(nodes[0]), (0, G.nA, G.R, 0))
            _, total = C.path_details(G, nodes)
            self.assertLessEqual(abs(total - res["value"]), 1e-9 * (1.0 + abs(res["value"])))

    def test_known_bodies_quick(self):
        """Cone, hull (ceiling path), radial optimum and two oblique cones (apex off centre; the e = 1 cone is
        outside class C0): feasible, every cell charge <= true cell drag, floor <= each total charge, and the
        backtracked path sums to the value."""
        G = C.GridH(C.CONFIGS["quick"])
        bidx = {n: C.body_index_h(G, n) for n in C.BODIES_H}
        for n, bi in bidx.items():
            self.assertEqual(bi["bad"], [], n)
        res, V_end, ptrs = C.run_dp_h(G, bodies=bidx)
        for n in C.BODIES_H:
            ch = res["body_charges"][n]
            for k in range(G.N):
                truth = C.BODIES_H[n]["cell"](float(G.t[k]), float(G.t[k + 1]))
                self.assertTrue(math.isfinite(ch[k]), (n, k))
                self.assertLessEqual(ch[k], truth + 1e-9, (n, k))
            self.assertLessEqual(res["floor"], sum(ch) + 1e-9)
        self.assertTrue(math.isfinite(res["floor"]))
        nodes = C.backtrack_h(G, V_end, ptrs)
        self.assertEqual(len(nodes), G.N + 1)
        _, total = C.path_details(G, nodes)
        self.assertLessEqual(abs(total - res["value"]), 1e-9 * (1.0 + abs(res["value"])))

    def test_oblique_cone_truth(self):
        """The oblique cone's per-cell drag integrates to pi (1 + 3 e^2 / 2), and e = 0 is the right cone."""
        for name, e in (("oblique_cone_e050", 0.5), ("oblique_cone_e100", 1.0)):
            bd = C.BODIES_H[name]
            tot = sum(bd["cell"](k / 10.0, (k + 1) / 10.0) for k in range(10))
            self.assertLessEqual(abs(tot - math.pi * (1.0 + 1.5 * e * e)), 1e-12)
            self.assertLessEqual(abs(bd["total"] - math.pi * (1.0 + 1.5 * e * e)), 1e-15)
        cone = C.BODIES_H["cone"]
        self.assertLessEqual(abs(C._oblique(0.0)["cell"](0.2, 0.3) - cone["cell"](0.2, 0.3)), 1e-15)


if __name__ == "__main__":
    unittest.main()
