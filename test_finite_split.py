# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Gate Z0 of arm 12s (PREREG-FINITE-SPLIT.md): tests of finite_split.py. Light: well under five minutes."""
import itertools
import math
import unittest

import numpy as np

import coupled_bound as cb
import finite_bound as fb
import finite_split as fs

PI = math.pi


def U_on(kind, Mg):
    return np.asarray(fb.U_KINDS[kind](cb.area_grid(Mg)), dtype=float)


def random_points(rng, n, coupling=True):
    t = rng.uniform(0.01, 3.0, n)
    a = rng.uniform(0.0, PI, n)
    U = rng.uniform(4.0, 2 * PI, n)
    w = np.exp(rng.uniform(math.log(1e-3), math.log(50.0), n))
    return t, a, w, U


class SlopeTests(unittest.TestCase):
    def test_value_is_finite_bound_psi(self):
        rng = np.random.default_rng(1)
        for coupling in (True, False):
            t, a, w, U = random_points(rng, 2000)
            for i in range(0, 2000, 97):
                val, _ = fs.psi_and_slope(t[i], a[i:i + 1], w[i:i + 1], U[i:i + 1], coupling)
                ref = fb.psi(t[i], a[i:i + 1], w[i:i + 1], U[i:i + 1], coupling)
                self.assertEqual(float(val[0]), float(ref[0]))

    def test_slope_matches_central_difference(self):
        rng = np.random.default_rng(2)
        for coupling in (True, False):
            t, a, w, U = random_points(rng, 3000)
            checked = 0
            for i in range(3000):
                h = 1e-6 * max(1.0, w[i])
                if w[i] - h <= 0:
                    continue
                g1 = fb.G_scalar(U[i], w[i])
                g2 = fb.G_scalar(t[i] * w[i] + 2 * a[i], w[i]) if coupling else -1.0
                if coupling and abs(g1 - g2) < 1e-4 * (1 + g1):
                    continue                      # near the kink of the max: no derivative to compare
                p = lambda x: fb.psi_scalar(t[i], a[i], x, U[i], coupling)
                num = (p(w[i] + h) - p(w[i] - h)) / (2 * h)
                s = fs.slope_one(t[i], a[i], w[i], U[i], coupling)
                self.assertAlmostEqual(s, num, delta=1e-5 * (1 + abs(num)))
                checked += 1
            self.assertGreater(checked, 1000)

    def test_tangent_line_lies_below(self):
        """The inequality Lemma F7 uses: Psi(w2) >= Psi(w1) + s(w1) (w2 - w1) for w2 >= w1 >= 0, ties included."""
        rng = np.random.default_rng(3)
        for coupling in (True, False):
            t, a, w1, U = random_points(rng, 20000)
            w1[::50] = 0.0
            w2 = w1 + np.exp(rng.uniform(math.log(1e-6), math.log(5.0), w1.size))
            for i in range(w1.size):
                v1, s1 = fs.psi_and_slope(t[i], a[i:i + 1], w1[i:i + 1], U[i:i + 1], coupling)
                v2, _ = fs.psi_and_slope(t[i], a[i:i + 1], w2[i:i + 1], U[i:i + 1], coupling)
                lhs, rhs = float(v2[0]), float(v1[0] + s1[0] * (w2[i] - w1[i]))
                self.assertGreaterEqual(lhs, rhs - 1e-12 * (1 + abs(lhs)))

    def test_slope_in_zero_one(self):
        rng = np.random.default_rng(4)
        for coupling in (True, False):
            t, a, w, U = random_points(rng, 50000)
            s = fs.psi_slope(t, a, w, U, coupling)
            self.assertTrue(np.all(np.isfinite(s)))
            self.assertTrue(np.all(s >= 0.0))
            self.assertTrue(np.all(s <= 1.0 + 1e-12))
        self.assertEqual(float(fs.psi_slope(0.5, np.array([0.0]), np.array([0.0]), np.array([4.0]))[0]), 0.0)

    def test_band_lower_bound_on_charge(self):
        """phi(x) >= x - 1/2, so G(L, w) >= w - L/2 (the band's premise)."""
        x = np.linspace(0.0, 20.0, 200001)
        self.assertTrue(np.all(fb.phi_env(x) >= x - 0.5 - 1e-15))


class DPTests(unittest.TestCase):
    def test_split_false_is_finite_bound_dp(self):
        for Mh in (0.7, 1.0, 3.0):
            for N, Mg in ((6, 60), (10, 200)):
                for kind, cpl in (("elem", True), ("bogosel", True), ("bogosel", False), ("disk", False)):
                    U = U_on(kind, Mg)
                    ref = fb.dp(Mh, N, Mg, lambda a, U=U: U, cpl)["dp_value"]
                    got = fs.dp_split(Mh, N, Mg, U, cpl, split=False, cap=None, band=False)["dp_value"]
                    self.assertEqual(got, ref, (Mh, N, Mg, kind, cpl))

    def test_band_and_cap_do_not_change_value(self):
        for Mh in (0.7, 3.0):
            for split in (False, True):
                U = U_on("bogosel", 400)
                cap = fs.upper_reference(Mh) + fs.CAP_MARGIN
                full = fs.dp_split(Mh, 10, 400, U, True, split, cap=None, band=False)["dp_value"]
                r = fs.dp_split(Mh, 10, 400, U, True, split, cap=cap, band=True)
                self.assertLess(r["max_band"], 400)
                self.assertFalse(r["hit_cap"])
                self.assertEqual(r["dp_value"], full)

    def brute(self, Mh, N, Mg, kind, coupling):
        """Minimum of Lemma F7's charge over every top cell, nonincreasing path and bit vector."""
        U = U_on(kind, Mg)
        best = math.inf
        for i_top in range(N):
            for tail in itertools.product(range(Mg + 1), repeat=i_top):
                path = [Mg] + list(tail)
                if any(path[n + 1] > path[n] for n in range(i_top)):
                    continue
                for bb in itertools.product((0, 1), repeat=i_top):
                    bits = [0] + list(bb)
                    best = min(best, fs.recompute_split(Mh, N, Mg, U, path, bits, coupling)["cost"])
        return best

    def test_bruteforce_small(self):
        for Mh, N, Mg in ((1.0, 3, 5), (0.7, 4, 4), (3.0, 3, 6)):
            for kind, cpl in (("elem", True), ("bogosel", True), ("disk", False)):
                U = U_on(kind, Mg)
                v = fs.dp_split(Mh, N, Mg, U, cpl, split=True, cap=None, band=False)["dp_value"]
                b = self.brute(Mh, N, Mg, kind, cpl)
                self.assertAlmostEqual(v, b, delta=1e-12 * max(1.0, b), msg=(Mh, N, Mg, kind, cpl))

    def test_path_recompute(self):
        for Mh, kind, cpl in ((1.0, "bogosel", True), (0.7, "elem", True), (1.5, "disk", False)):
            U = U_on(kind, 800)
            cap = (fb.newton_radial(Mh)["F"] if kind == "disk" else fs.upper_reference(Mh)) + fs.CAP_MARGIN
            r = fs.dp_split(Mh, 20, 800, U, cpl, True, cap=cap, band=True, keep_path=True)
            rec = fs.recompute_split(Mh, 20, 800, U, r["path_idx"], r["bits"], cpl)
            self.assertTrue(rec["monotone"] and rec["starts_at_top"] and rec["bit0_ok"])
            self.assertEqual(rec["top_cell"], r["top_cell"])
            self.assertAlmostEqual(rec["cost"], r["dp_value"], delta=1e-12 * max(1.0, r["dp_value"]))
            self.assertGreater(rec["credit"], 0.0)


class LemmaTests(unittest.TestCase):
    def test_known_bodies(self):
        """plain <= split <= jensen <= true F for Newton's radial body and the cone; the DP is below both."""
        N, Mg = 20, 1600
        for Mh in (0.7, 1.0, 1.5, 3.0):
            t = fb.height_grid(Mh, N)
            for kind, cpl in (("elem", True), ("bogosel", True), ("disk", False)):
                U = U_on(kind, Mg)
                cap = (fb.newton_radial(Mh)["F"] if kind == "disk" else fs.upper_reference(Mh)) + fs.CAP_MARGIN
                v = fs.dp_split(Mh, N, Mg, U, cpl, True, cap=cap, band=True)["dp_value"]
                for name, prof, truth in fs.known_bodies(Mh):
                    pc = fs.profile_costs(Mh, N, Mg, U, [prof(float(x)) for x in t[:N]], cpl)
                    self.assertTrue(pc["monotone"])
                    self.assertEqual(pc["start_index"], Mg)
                    self.assertLessEqual(pc["plain"], pc["split"] + 1e-15)
                    self.assertLessEqual(pc["split"], pc["jensen"] * (1 + 1e-12) + 1e-15, (Mh, kind, name))
                    self.assertLessEqual(pc["jensen"], truth + 1e-9, (Mh, kind, name))
                    self.assertLessEqual(v, pc["split"] + 1e-12, (Mh, kind, name))
                if kind == "bogosel":
                    pr = fs.profile_costs(Mh, N, Mg, U, [fs.known_bodies(Mh)[0][1](float(x)) for x in t[:N]], cpl)
                    self.assertGreater(pr["split"], pr["plain"])

    def test_random_profiles_split_le_jensen(self):
        """Lemma F7 on arbitrary nonincreasing area profiles (not only bodies): plain <= split <= jensen."""
        rng = np.random.default_rng(5)
        N, Mg = 12, 300
        for trial in range(60):
            Mh = float(rng.choice([0.7, 1.0, 1.5, 3.0]))
            kind, cpl = [("elem", True), ("bogosel", True), ("disk", False)][trial % 3]
            U = U_on(kind, Mg)
            steps = rng.exponential(1.0, N)
            steps[rng.random(N) < 0.2] = 0.0
            cum = np.cumsum(steps)
            tot = cum[-1] + rng.exponential(1.0) + 1e-9
            A = [PI] + [PI * (1.0 - c / tot) for c in cum[:N - 1]]
            pc = fs.profile_costs(Mh, N, Mg, U, A, cpl)
            self.assertTrue(pc["monotone"])
            self.assertLessEqual(pc["plain"], pc["split"] + 1e-15)
            self.assertLessEqual(pc["split"], pc["jensen"] * (1 + 1e-12) + 1e-15, (trial, Mh, kind))

    def test_disk_split_below_radial(self):
        """Soundness check S1 on a small grid: the disk relaxation with the correction stays below Newton's radial
        value, and the correction raises it."""
        for Mh in (0.7, 1.0, 3.0):
            U = U_on("disk", 1600)
            F = fb.newton_radial(Mh)["F"]
            v = fs.dp_split(Mh, 20, 1600, U, False, True, cap=F + fs.CAP_MARGIN, band=True)["dp_value"]
            p = fs.dp_split(Mh, 20, 1600, U, False, False, cap=F + fs.CAP_MARGIN, band=True)["dp_value"]
            self.assertLessEqual(v, F + 1e-9)
            self.assertGreater(v, p)


if __name__ == "__main__":
    unittest.main()
