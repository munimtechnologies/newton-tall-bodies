# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for coupled_fine.py (arm 10b, PREREG-COUPLED-FINE.md, gate G0).

dp_fast must compute the same minimum as the published coupled_bound.dp and as the brute-force reference
of test_coupled_bound.py, in all eight settings; its recovered path must cost exactly its value under the
scalar reference functions; and the band and cap arguments must hold on every grid the plans use."""
import math
import unittest

import numpy as np

import coupled_bound as cb
import coupled_fine as cf
from test_coupled_bound import brute_dp

PI = math.pi
SETTINGS = ((True, True), (False, False), (True, False), (False, True))


def U_on(kind, M):
    return np.asarray(cb.U_KINDS[kind](cb.area_grid(M)), dtype=float)


class MatchesPublishedProgramme(unittest.TestCase):
    def test_matches_brute_force_all_settings(self):
        N, M = 6, 40
        for kind in ("elem", "bogosel"):
            U = U_on(kind, M)
            for cpl, con in SETTINGS:
                ref = min(brute_dp(N, M, cb.U_KINDS[kind], cpl, con), cf.CAP_FINE)
                got = cf.dp_fast(N, M, U, cpl, con)["dp_value"]
                self.assertAlmostEqual(got, ref, delta=1e-12 * max(1.0, ref), msg=f"{kind} {cpl} {con}")

    def test_matches_coupled_bound_dp_all_settings(self):
        for N, M in ((20, 1000), (37, 1500)):
            for kind in ("elem", "bogosel"):
                U = U_on(kind, M)
                for cpl, con in SETTINGS:
                    ref = cb.dp(N, M, cb.U_KINDS[kind], cpl, con)["dp_value"]
                    self.assertLess(ref, cf.CAP_FINE)
                    got = cf.dp_fast(N, M, U, cpl, con)
                    self.assertFalse(got["hit_cap"])
                    self.assertAlmostEqual(got["dp_value"], ref, delta=1e-12 * max(1.0, ref),
                                           msg=f"{N} {M} {kind} {cpl} {con}")

    def test_keep_path_does_not_change_value(self):
        U = U_on("bogosel", 1200)
        a = cf.dp_fast(25, 1200, U)["dp_value"]
        b = cf.dp_fast(25, 1200, U, keep_path=True)["dp_value"]
        self.assertEqual(a, b)


class PathRecovery(unittest.TestCase):
    def test_path_costs_its_value_and_is_feasible(self):
        for kind, N, M in (("elem", 30, 1500), ("bogosel", 40, 2400)):
            U = U_on(kind, M)
            r = cf.dp_fast(N, M, U, keep_path=True)
            path = r["path_idx"]
            self.assertEqual(len(path), N + 1)
            self.assertTrue(all(x >= y for x, y in zip(path, path[1:])))
            rec = cf.recompute_path(N, M, U, path)
            self.assertTrue(rec["feasible"], rec)
            self.assertTrue(rec["starts_at_top"] and rec["ends_at_zero"])
            self.assertAlmostEqual(rec["cost"], r["dp_value"], delta=1e-12 * max(1.0, r["dp_value"]))
            # the programme's minimum is never above a true body's index path on the same grid
            for prof in (cb.cone_area, cb.radial_area, cf.ceiling_area):
                pc = cb.path_cost(N, M, lambda arr: U, prof)
                self.assertTrue(pc["feasible"])
                self.assertLessEqual(r["dp_value"], pc["cost"] + 1e-12)


class BandAndCap(unittest.TestCase):
    def test_band_argument_on_every_planned_grid(self):
        grids = set((N, M) for plan in cf.PLANS.values() for _, N, M in plan)
        for N, M in grids:
            dt, h = 1.0 / N, cb.A_TOP / M
            B = cf.band_width(dt, h, M)
            self.assertLess(B, M)
            self.assertLessEqual(B, 32767)
            a = cb.area_grid(M)
            # smallest drop lower bound outside the band, measured on the actual float grid
            j = np.arange(B + 1, M + 1)
            drop = float(np.min(a[j - 1] - a[j - (B + 1)]))
            w = drop / dt
            self.assertGreaterEqual(dt * w ** 3 / (2 * PI * cb.UP) ** 2, cf.CAP_FINE)

    def test_cap_is_above_the_ceiling(self):
        self.assertGreater(cf.CAP_FINE, PI / 2 + 0.1)
        for kind in ("elem", "bogosel"):
            for N, M in ((60, 3000), (100, 8000)):
                pc = cb.path_cost(N, M, cb.U_KINDS[kind], cf.ceiling_area)
                self.assertTrue(pc["feasible"])
                self.assertLessEqual(pc["cost"], PI / 2 + 1e-9)

    def test_smaller_cap_gives_same_value_below_it(self):
        U = U_on("elem", 1000)
        r1 = cf.dp_fast(20, 1000, U, cap=cf.CAP_FINE)["dp_value"]
        r2 = cf.dp_fast(20, 1000, U, cap=cb.CAP)["dp_value"]
        self.assertAlmostEqual(r1, r2, delta=1e-13)


class Summary(unittest.TestCase):
    def test_quick_plan_runs_and_passes_its_checks(self):
        cache = {}
        res = {"runs": [cf.run_one(k, N, M, cache) for k, N, M in cf.PLANS["quick"]]}
        for r in res["runs"]:
            self.assertTrue(r["ok"], r["checks"])
            self.assertLess(r["bound_lo"], r["dp_value"])
        s = cf.summarise(res, "quick")
        self.assertEqual(s["gates"], "ok")
        self.assertIsNone(s["reproduction_ok"])


if __name__ == "__main__":
    unittest.main()
