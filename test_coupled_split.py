# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for coupled_split.py (arm 10c, PREREG-COUPLED-SPLIT.md, gate G0).

1. With split=False the programme is exactly the published one (coupled_bound.dp), in all eight settings.
2. With split=True it equals an independent brute force over every index path, whose node credit is the
   closed form hc * min(s_(i-1), s_i) (no bits), in all eight settings and on two tiny grids.
3. Lemma 7 itself: for explicit and random nonincreasing area profiles, the published charge <= the split
   charge <= the Jensen sum with the TRUE drops; the unconstrained programme is never above a profile's split
   charge; and without coupling or constraints the programme stays below the exact continuum minimum
   (Corollary 1 of LOWER-BOUND.md, 0.92449...).
4. The recovered (path, bits) costs exactly the value under the scalar reference functions."""
import itertools
import math
import unittest

import numpy as np

import coupled_bound as cb
import coupled_split as cs

PI = math.pi
SETTINGS = ((True, True), (False, False), (True, False), (False, True))


def U_on(kind, M):
    return np.asarray(cb.U_KINDS[kind](cb.area_grid(M)), dtype=float)


def brute_split(N, M, U, coupling, constraints):
    """Minimum over every nonincreasing index path M -> 0 of plain charge + sum hc min(s_(i-1), s_i)."""
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    hc = cs.min_spacing(a)
    t = cb.time_grid(N)
    best = math.inf
    for mids in itertools.combinations_with_replacement(range(M, -1, -1), N - 1):
        path = (M,) + mids + (0,)
        total, slopes, ok = 0.0, [], True
        for i in range(N):
            j, k = path[i], path[i + 1]
            t0, t1 = float(t[i]), float(t[i + 1])
            if not cb.edge_feasible(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(am1[k]), constraints):
                ok = False
                break
            total += cb.edge_cost(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
            slopes.append(cs.edge_slope(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling))
        if not ok:
            continue
        total += sum(hc * min(slopes[i - 1], slopes[i]) for i in range(1, N))
        best = min(best, total)
    return best


def random_profile(rng):
    K = int(rng.integers(2, 40))
    kt = np.sort(np.concatenate(([0.0, 1.0], rng.random(K))))
    inc = rng.random(K + 1) ** int(rng.integers(1, 5))
    csum = np.concatenate(([0.0], np.cumsum(inc)))
    vals = PI * (1.0 - csum / csum[-1])           # pi at t = 0, exactly 0 at t = 1, nonincreasing
    return lambda x: float(np.interp(x, kt, vals))


class PublishedProgrammeWhenSplitOff(unittest.TestCase):
    def test_split_false_equals_coupled_bound_dp(self):
        for N, M in ((20, 1000), (37, 1500)):
            for kind in ("elem", "bogosel"):
                U = U_on(kind, M)
                for cpl, con in SETTINGS:
                    ref = cb.dp(N, M, cb.U_KINDS[kind], cpl, con)["dp_value"]
                    self.assertLess(ref, cs.CAP_SPLIT)
                    got = cs.dp_split(N, M, U, cpl, con, split=False)
                    self.assertAlmostEqual(got["dp_value"], ref, delta=1e-12 * max(1.0, ref),
                                           msg=f"{N} {M} {kind} {cpl} {con}")

    def test_split_never_below_published(self):
        for kind in ("elem", "bogosel"):
            U = U_on(kind, 1200)
            for cpl, con in SETTINGS:
                p = cs.dp_split(24, 1200, U, cpl, con, split=False)["dp_value"]
                q = cs.dp_split(24, 1200, U, cpl, con)["dp_value"]
                self.assertGreaterEqual(q, p - 1e-13)


class BruteForce(unittest.TestCase):
    def test_matches_brute_force_all_settings(self):
        below_cap = 0
        for N, M in ((5, 24), (6, 14)):
            for kind in ("elem", "bogosel"):
                U = U_on(kind, M)
                for cpl, con in SETTINGS:
                    ref = brute_split(N, M, U, cpl, con)
                    below_cap += ref < cs.CAP_SPLIT
                    ref = min(ref, cs.CAP_SPLIT)
                    got = cs.dp_split(N, M, U, cpl, con)["dp_value"]
                    self.assertAlmostEqual(got, ref, delta=1e-12 * max(1.0, ref), msg=f"{N} {M} {kind} {cpl} {con}")
                    gp = cs.dp_split(N, M, U, cpl, con, keep_path=True)
                    self.assertEqual(gp["dp_value"], got)
        self.assertGreater(below_cap, 0)            # the comparison is not only at the cap


class LemmaSeven(unittest.TestCase):
    def test_min_spacing_is_a_lower_bound(self):
        for M in (14, 1000, 16000, 64000):
            a = cb.area_grid(M)
            hc = cs.min_spacing(a)
            self.assertGreater(hc, 0.0)
            self.assertTrue(all(float(a[j]) - float(a[j - 1]) >= hc for j in range(1, M + 1)))

    def test_slope_is_a_subgradient(self):
        # phi(w) >= phi(w0) + phi'(w0) (w - w0) for the cell integrand, checked on many (w0, w)
        rng = np.random.default_rng(3)
        for _ in range(3000):
            aj = float(rng.random() * PI)
            Uj = float(rng.uniform(4.0, 2 * PI))
            cpl = bool(rng.integers(0, 2))
            w0, w = float(rng.random() * 20), float(rng.random() * 20)
            dt = 0.01
            s = cs.edge_slope(0.0, dt, aj, w0 * dt, 0.0, Uj, cpl) if w0 > 0 else 0.0
            # edge_slope uses t1 = dt here; recompute phi with the same t1
            f = lambda x: cb.lam(dt, aj, x, Uj, cpl)
            self.assertGreaterEqual(f(w) + 1e-12 * max(1.0, f(w)), f(w0) + s * (w - w0))
            # finite-difference sanity: s lies between the one-sided difference quotients
            if w0 > 1e-3:
                e = 1e-6 * w0
                self.assertLessEqual((f(w0) - f(w0 - e)) / e, s * (1 + 1e-5) + 1e-9)
                self.assertGreaterEqual((f(w0 + e) - f(w0)) / e, s * (1 - 1e-5) - 1e-9)

    def test_known_profiles_plain_le_split_le_jensen(self):
        for kind in ("elem", "bogosel"):
            for N, M in ((40, 2000), (100, 8000)):
                U = U_on(kind, M)
                for name, prof, truth in cs.KNOWN:
                    for cpl in (True, False):
                        pc = cs.profile_costs(N, M, U, prof, cpl, True)
                        self.assertTrue(pc["feasible"], (kind, N, M, name))
                        self.assertEqual(pc["start_index"], M)
                        self.assertEqual(pc["end_index"], 0)
                        self.assertLessEqual(pc["plain"], pc["split"])
                        self.assertLessEqual(pc["split"], pc["jensen"] * (1 + 1e-12) + 1e-15, (kind, name, cpl))
                        self.assertLessEqual(pc["split"], truth + 1e-9)
                        self.assertLess(pc["plain"], pc["split"])   # the credit is not empty

    def test_random_profiles_plain_le_split_le_jensen(self):
        rng = np.random.default_rng(11)
        gained = 0
        for trial in range(60):
            prof = random_profile(rng)
            N = int(rng.integers(5, 60))
            M = int(rng.integers(50, 3000))
            kind = "bogosel" if trial % 3 == 0 else "elem"
            U = U_on(kind, M)
            cpl = bool(trial % 2)
            pc = cs.profile_costs(N, M, U, prof, cpl, False)
            self.assertEqual(pc["start_index"], M)
            self.assertEqual(pc["end_index"], 0)
            self.assertLessEqual(pc["plain"], pc["split"])
            self.assertLessEqual(pc["split"], pc["jensen"] * (1 + 1e-12) + 1e-15, trial)
            gained += pc["split"] > pc["plain"]
            # the unconstrained programme is a minimum over a set that contains this profile's path
            if trial < 12:
                v = cs.dp_split(N, M, U, cpl, False)["dp_value"]
                self.assertLessEqual(v, min(pc["split"], cs.CAP_SPLIT) + 1e-12)
        self.assertGreater(gained, 10)              # the inequality is exercised with a nonempty credit

    def test_below_exact_continuum_minimum_without_coupling(self):
        closed = cb.elementary_closed_form()
        for N, M in ((40, 2000), (60, 4000)):
            U = U_on("elem", M)
            v = cs.dp_split(N, M, U, False, False)["dp_value"]
            p = cs.dp_split(N, M, U, False, False, split=False)["dp_value"]
            self.assertLessEqual(v, closed + 1e-12)
            self.assertGreater(v, p)


class PathRecovery(unittest.TestCase):
    def test_path_and_bits_cost_the_value(self):
        for kind, N, M, cpl, con in (("elem", 30, 1500, True, True), ("bogosel", 40, 2400, True, True),
                                     ("elem", 25, 1000, False, False), ("bogosel", 20, 900, True, False)):
            U = U_on(kind, M)
            r = cs.dp_split(N, M, U, cpl, con, keep_path=True)
            path, bits = r["path_idx"], r["bits"]
            self.assertEqual(len(path), N + 1)
            self.assertEqual(len(bits), N + 1)
            self.assertTrue(all(x >= y for x, y in zip(path, path[1:])))
            rec = cs.recompute_split(N, M, U, path, bits, cpl, con)
            self.assertTrue(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"], rec)
            self.assertTrue(rec["bits_ends_ok"], bits)
            self.assertAlmostEqual(rec["cost"], r["dp_value"], delta=1e-12 * max(1.0, r["dp_value"]))
            self.assertEqual(cs.dp_split(N, M, U, cpl, con)["dp_value"], r["dp_value"])


class BandAndPlans(unittest.TestCase):
    def test_band_argument_on_every_planned_grid(self):
        grids = set((N, M) for plan in cs.PLANS.values() for _, N, M, _, _ in plan)
        for N, M in grids:
            dt, h = 1.0 / N, cb.A_TOP / M
            B = cs.band_width(dt, h, M)
            self.assertLess(B, M)
            self.assertLessEqual(2 * B + 1, 32767)
            a = cb.area_grid(M)
            j = np.arange(B + 1, M + 1)
            drop = float(np.min(a[j - 1] - a[j - (B + 1)]))
            w = drop / dt
            self.assertGreaterEqual(dt * w ** 3 / (2 * PI * cb.UP) ** 2, cs.CAP_SPLIT)

    def test_every_plan_has_a_soundness_run(self):
        for name, plan in cs.PLANS.items():
            self.assertTrue(any(not c and not k for _, _, _, c, k in plan), name)

    def test_quick_plan_runs_and_passes_its_checks(self):
        cache = {}
        res = {"runs": [cs.run_one(k, N, M, c, q, cache) for k, N, M, c, q in cs.PLANS["quick"]]}
        for r in res["runs"]:
            self.assertTrue(r["ok"], r["checks"])
            self.assertLess(r["bound_lo"], r["dp_value"])
        s = cs.summarise(res, "quick")
        self.assertEqual(s["gates"], "ok")
        self.assertTrue(s["S0"])


if __name__ == "__main__":
    unittest.main()
