# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for coupled_finer.py (arm 10d, PREREG-COUPLED-FINER.md, gate H0).

The programme itself is tested by test_coupled_fine.py and test_coupled_bound.py, which gate H0 also runs.
Here: the band and cap arguments and the int16 back-pointers hold on every grid of plans E and F; the
largest back-pointer array fits the job's memory; the error model reproduces the values it was fitted on
(so the predictions in the pre-registration are the model's own); and the summary applies gates H1 and H2."""
import math
import unittest

import numpy as np

import coupled_bound as cb
import coupled_fine as cf
import coupled_finer as cg

PI = math.pi


class Grids(unittest.TestCase):
    def test_band_argument_and_int16_on_every_planned_grid(self):
        grids = set((N, M) for plan in cg.PLANS.values() for _, N, M in plan)
        for N, M in grids:
            dt, h = 1.0 / N, cb.A_TOP / M
            B = cf.band_width(dt, h, M)
            self.assertLess(B, M)
            self.assertLessEqual(B, cg.INT16_MAX, (N, M, B))
            a = cb.area_grid(M)
            j = np.arange(B + 1, M + 1)
            drop = float(np.min(a[j - 1] - a[j - (B + 1)]))
            w = drop / dt
            self.assertGreaterEqual(dt * w ** 3 / (2 * PI * cb.UP) ** 2, cf.CAP_FINE, (N, M))

    def test_back_pointer_memory(self):
        biggest = max(N * (M + 1) * 2 for plan in cg.PLANS.values() for _, N, M in plan)
        self.assertLessEqual(biggest, 450 * 1024 ** 2)

    def test_rounding_margin(self):
        u = 2.0 ** -53
        nmax = max(N for plan in cg.PLANS.values() for _, N, _ in plan)
        self.assertLess((19 + nmax) * u, 1e-13)
        self.assertLess((19 + nmax) * u, cf.SAFETY / 1000)


class Model(unittest.TestCase):
    def test_reproduces_the_fitted_values(self):
        fitted = {("bogosel", 100, 8000): 1.4038054819003556,
                  ("bogosel", 100, 64000): 1.433498782670289,
                  ("bogosel", 400, 64000): 1.4424579358612426,
                  ("elem", 100, 8000): 1.386785013,
                  ("elem", 200, 16000): 1.402144090,
                  ("elem", 200, 64000): 1.4266600833069074}
        for k, v in fitted.items():
            self.assertAlmostEqual(cg.model_value(*k), v, delta=2e-6, msg=str(k))

    def test_out_of_sample_values_stated_in_the_preregistration(self):
        self.assertAlmostEqual(cg.model_value("bogosel", 200, 16000), 1.4179085187920013, delta=4e-4)
        self.assertAlmostEqual(cg.model_value("bogosel", 50, 4000), 1.375775534, delta=9e-4)

    def test_predictions_table(self):
        table = {("bogosel", 400, 128000): 1.450942, ("bogosel", 800, 128000): 1.446072,
                 ("bogosel", 800, 256000): 1.454556, ("elem", 800, 256000): 1.438179}
        for k, v in table.items():
            self.assertAlmostEqual(cg.model_value(*k), v, delta=1.5e-6, msg=str(k))


def fake_run(kind, N, M, value, ok=True, band=100):
    checks = {"path_recomputed_matches": True, "no_cap": ok}
    return {"U": kind, "N": N, "M": M, "bound_lo": value, "checks": checks, "ok": ok, "max_band": band}


class SummaryGates(unittest.TestCase):
    def test_h1_passes_and_fails(self):
        good = {"runs": [fake_run("bogosel", 100, 8000, cg.REF_100_8000),
                         fake_run("bogosel", 400, 128000, 1.451)]}
        s = cg.summarise(good, "E")
        self.assertEqual(s["gates"], "ok")
        self.assertTrue(s["reproduction_ok"])
        self.assertTrue(s["PG3_bogosel_400x128000_within_0.003_of_model"])
        bad = {"runs": [fake_run("bogosel", 100, 8000, cg.REF_100_8000 + 1e-9)]}
        self.assertTrue(cg.summarise(bad, "E")["gates"].startswith("fail"))
        missing = {"runs": [fake_run("bogosel", 400, 128000, 1.451)]}
        self.assertIn("missing", cg.summarise(missing, "E")["gates"])

    def test_h2_check_and_band(self):
        res = {"runs": [fake_run("bogosel", 100, 8000, cg.REF_100_8000),
                        fake_run("bogosel", 800, 256000, 1.455, ok=False)]}
        self.assertIn("no_cap", cg.summarise(res, "E")["gates"])
        res = {"runs": [fake_run("bogosel", 100, 8000, cg.REF_100_8000),
                        fake_run("bogosel", 800, 256000, 1.455, band=40000)]}
        self.assertIn("band_over_int16", cg.summarise(res, "E")["gates"])

    def test_quick_plan_runs_and_passes(self):
        cache = {}
        runs = []
        for k, N, M in cg.PLANS["quick"]:
            r = cf.run_one(k, N, M, cache)
            self.assertTrue(r["ok"], r["checks"])
            self.assertLess(r["bound_lo"], r["dp_value"])
            runs.append(r)
        s = cg.summarise({"runs": runs}, "quick")
        self.assertEqual(s["gates"], "ok")
        self.assertIsNone(s["reproduction_ok"])


if __name__ == "__main__":
    unittest.main()
