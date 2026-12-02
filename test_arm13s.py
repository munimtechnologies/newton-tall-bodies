#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for arm13s_split.py (PREREG-ARM13S.md, NOTE-ARM13S-SPLIT.md). No hand-guessed numeric thresholds: every
comparison is against an independent computation (scalar reference, brute-force enumeration, the original
programmes arm13b_dp.run_dp and arm13c_dp.run_dp_h) or a proved inequality (charge <= true cell drag, vertex
minimum <= value at any point of the box), with float-margin tolerances only."""
import itertools
import math
import random
import unittest

import numpy as np

import arm13b_dp as B
import arm13c_dp as C
import arm13s_split as S

TINY_B = {"N": 3, "R": 6, "nAc": 3, "mult": 2, "nP": 6, "n_sub": 1, "nq": 6}
TINY_C = {"N": 4, "R": 6, "nAc": 3, "mult": 2, "nP": 6, "n_sub": 2, "nq": 6}


def split_ref(G, Gbs, coef, m, p, drop):
    """Scalar Lemma 8 charge, written from NOTE-ARM13S-SPLIT.md."""
    c = float(coef[p])
    g = float(Gbs[m, p])
    lin = c * drop
    return lin - abs(c) * S.DM + g - S.FM * (abs(lin) + (abs(g) if math.isfinite(g) else 0.0))


def centre_obj(G, Gbs, coef, m, p, d):
    c = float(coef[p])
    g = float(Gbs[m, p])
    lin = c * (d * G.h)
    return lin + g - S.FM * (abs(lin) + (abs(g) if math.isfinite(g) else 0.0))


class TestLemma8Algebra(unittest.TestCase):
    def test_regrouping_and_vertex_minimum(self):
        """sum_k c_k (d_k h - phi_k + phi_(k+1)) = sum_k c_k d_k h + sum_(k=1..n-1) phi_k (c_(k-1) - c_k) when
        phi_0 = phi_n = 0; its minimum over the box [0, h]^(n-1) is the vertex minimum, which has the closed form
        sum_k c_k d_k h + sum_k h min(0, c_(k-1) - c_k), and no point of the box is below it."""
        rnd = random.Random(8)
        for _ in range(200):
            n = rnd.randrange(2, 7)
            h = rnd.uniform(0.01, 0.5)
            c = [rnd.uniform(-3.0, 3.0) for _ in range(n)]
            d = [rnd.randrange(0, 5) for _ in range(n)]

            def total(phi):
                return sum(c[k] * (d[k] * h - phi[k] + phi[k + 1]) for k in range(n))

            vmin = min(total([0.0] + [h * x for x in bits] + [0.0])
                       for bits in itertools.product((0, 1), repeat=n - 1))
            base = sum(c[k] * d[k] * h for k in range(n))
            closed = base + sum(h * min(0.0, c[k - 1] - c[k]) for k in range(1, n))
            self.assertLessEqual(abs(vmin - closed), 1e-12 * (1.0 + abs(closed)))
            for _ in range(20):
                phi = [0.0] + [rnd.uniform(0.0, h) for _ in range(n - 1)] + [0.0]
                tv = total(phi)
                self.assertGreaterEqual(tv, vmin - 1e-12 * (1.0 + abs(vmin)))
                regroup = base + sum(phi[k] * (c[k - 1] - c[k]) for k in range(1, n))
                self.assertLessEqual(abs(tv - regroup), 1e-12 * (1.0 + abs(tv)))


class TestTables(unittest.TestCase):
    def _check(self, var):
        G = var.make_grid(var.configs["quick"])
        Dlo, Dhi = B.dsel(G)
        rnd = random.Random(21)
        checked = 0
        for _ in range(12):
            k = rnd.randrange(G.N)
            b = G.R if k == 0 else rnd.randrange(G.R + 1)
            s = 0 if k == 0 else rnd.randrange(G.nS)
            need = np.zeros((G.R + 1, G.nS), dtype=bool)
            need[b, s] = True
            Gbs = var.g_table(G, k, need)[b, s]
            coef = var.coef(G, k)
            E = var.etab(G, Gbs, Dlo, Dhi, coef)
            E2, arg = S.split_table(G, Gbs, coef)
            cmax = float(np.max(np.abs(coef)))
            for m in range(Gbs.shape[0]):
                if not np.all(np.isfinite(Gbs[m])):
                    self.assertTrue(np.all(np.isinf(E2[m])))
                    continue
                for d in range(G.nA + 1):
                    p = int(arg[m, d])
                    best = max(centre_obj(G, Gbs, coef, m, q, d) for q in range(len(coef)))
                    self.assertGreaterEqual(centre_obj(G, Gbs, coef, m, p, d), best - 1e-12 * (1.0 + abs(best)))
                    for i, delta in enumerate((-1, 0, 1)):
                        ref = split_ref(G, Gbs, coef, m, p, (d + delta) * G.h)
                        self.assertLessEqual(abs(E2[m, d, i] - ref), 1e-12 * (1.0 + abs(ref)))
                    # proved: the centre charge with the best centre pair is at least the plain worst-drop charge
                    tol = 1e-9 * (1.0 + abs(E[m, d])) + S.FM * cmax * G.h + S.DM * cmax
                    self.assertGreaterEqual(E2[m, d, 1], E[m, d] - tol)
                    checked += 1
        self.assertGreater(checked, 50)

    def test_tables_13b(self):
        self._check(S.Variant("13b"))

    def test_tables_13c(self):
        self._check(S.Variant("13c"))


def brute(G, var):
    """Explicit enumeration of every admitted index path (plain) and every path with every admitted bit pattern
    (split), with the charges recomputed by the scalar formula."""
    full = np.ones((G.R + 1, G.nS), dtype=bool)
    Dlo, Dhi = B.dsel(G)
    plain = {(G.nA, G.R, 0): 0.0}
    split = {(G.nA, G.R, 0, 0): 0.0}

    def ok(kn, jn, c):
        if kn < G.N:
            return bool(var.state_mask(G, kn)[jn, c])
        return jn == 0

    for k in range(G.N):
        tab = var.g_table(G, k, full)
        coef = var.coef(G, k)
        np_, ns_ = {}, {}
        for (j, b, s), v in plain.items():
            E = var.etab(G, tab[b, s], Dlo, Dhi, coef)
            for c, q, smax in var.rho_moves(G, k, b):
                if s > smax:
                    continue
                sn = max(s, q)
                for jn in range(j + 1):
                    if not ok(k + 1, jn, c):
                        continue
                    tot = v + float(E[G.jc[j], j - jn])
                    key = (jn, c, sn)
                    if tot < np_.get(key, math.inf):
                        np_[key] = tot
        for (j, b, s, beta), v in split.items():
            arg = S.split_args(G, tab[b, s], coef)
            for c, q, smax in var.rho_moves(G, k, b):
                if s > smax:
                    continue
                sn = max(s, q)
                for jn in range(j + 1):
                    if not ok(k + 1, jn, c):
                        continue
                    m = int(G.jc[j])
                    p = int(arg[m, j - jn])
                    for beta2 in (0, 1):
                        if jn == 0 and beta2 == 1:
                            continue
                        e = split_ref(G, tab[b, s], coef, m, p, (j - jn + beta2 - beta) * G.h)
                        tot = v + e
                        key = (jn, c, sn, beta2)
                        if tot < ns_.get(key, math.inf):
                            ns_[key] = tot
        if var.collapse and k + 1 == G.K:
            cp, cs = {}, {}
            for (j, b, s), v in np_.items():
                cp[(j, b, 0)] = min(v, cp.get((j, b, 0), math.inf))
            for (j, b, s, beta), v in ns_.items():
                cs[(j, b, 0, beta)] = min(v, cs.get((j, b, 0, beta), math.inf))
            np_, ns_ = cp, cs
        plain, split = np_, ns_
    vp = min(plain.values()) if plain else math.inf
    vs = min([v for v in split.values() if math.isfinite(v)] or [math.inf])
    return vp, vs


class TestProgramme(unittest.TestCase):
    def _brute(self, var, cfg):
        G = var.make_grid(cfg)
        vp, vs = brute(G, var)
        res = S.run_split(G, var)
        for a, b in ((res["value_plain"], vp), (res["value_split"], vs)):
            if math.isinf(b):
                self.assertTrue(math.isinf(a))
            else:
                self.assertLessEqual(abs(a - b), 1e-12 * (1.0 + abs(b)))
        self.assertEqual(math.isinf(vp), math.isinf(vs))       # the same index paths are admitted

    def test_bruteforce_tiny_13b(self):
        self._brute(S.Variant("13b"), TINY_B)

    def test_bruteforce_tiny_13c(self):
        self._brute(S.Variant("13c"), TINY_C)

    def test_plain_equals_original_programmes(self):
        """The plain value equals arm13b_dp.run_dp and arm13c_dp.run_dp_h on the same grid."""
        var = S.Variant("13b")
        G = var.make_grid(B.CONFIGS["quick"])
        ref = B.run_dp(G)[0]["value"]
        got = S.run_split(G, var)["value_plain"]
        self.assertLessEqual(abs(got - ref), 1e-12 * (1.0 + abs(ref)))
        var = S.Variant("13c")
        G = var.make_grid(C.CONFIGS["quick"])
        ref = C.run_dp_h(G)[0]["value"]
        got = S.run_split(G, var)["value_plain"]
        self.assertLessEqual(abs(got - ref), 1e-12 * (1.0 + abs(ref)))

    def test_known_bodies_quick(self):
        """Every known body (two of them outside C0 for 13c): admitted, phi in [0, h], every plain and split cell
        charge at most the true cell drag, and the programme values at most the bodies' charges (gates M1, M2)."""
        for name in ("13b", "13c"):
            var = S.Variant(name)
            r = S.run_config(var, "quick", var.configs["quick"], lambda msg: None)
            for n, b in r["bodies"].items():
                self.assertTrue(b["feasible"], (name, n, b["infeasible_steps"]))
                self.assertTrue(b["phi_ok"], (name, n))
                for cell in b["cells"]:
                    self.assertTrue(math.isfinite(cell["split"]), (name, n, cell["k"]))
                    self.assertLessEqual(cell["plain"], cell["truth"] + 1e-9, (name, n, cell["k"]))
                    self.assertLessEqual(cell["split"], cell["truth"] + 1e-9, (name, n, cell["k"]))
            self.assertTrue(math.isfinite(r["value_plain"]) and math.isfinite(r["value_split"]), name)
            g = S.gates_for(r)
            self.assertTrue(all(g.values()), (name, g))


if __name__ == "__main__":
    unittest.main()
