# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for finite_bound.py (arm 12, FINITE-BOUND.md, gate F0)."""
import math
import random
import unittest

import numpy as np

import coupled_bound as cb
import finite_bound as fb

PI = math.pi


def true_phi(x):
    return x ** 3 / (1 + x * x)


def brute_dp(Mh, N, Mg, U_of_grid, coupling):
    """Scalar O(N Mg^2) reference for fb.dp, built from the scalar cost functions."""
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(U_of_grid(a), dtype=float)
    t = fb.height_grid(Mh, N)
    V = [math.inf] * (Mg + 1)
    V[Mg] = 0.0
    best = math.inf
    for i in range(N):
        t1 = float(t[i + 1])
        dt = t1 - float(t[i])
        for j in range(Mg + 1):
            if V[j] < math.inf:
                best = min(best, V[j] + fb.term_cost_scalar(dt, t1, a[j], am1[j], U[j], coupling))
        if i == N - 1:
            break
        W = [math.inf] * (Mg + 1)
        for k in range(Mg + 1):
            for j in range(k, Mg + 1):
                if V[j] < math.inf:
                    c = V[j] + fb.edge_cost_scalar(dt, t1, a[j], am1[j], a[k], U[j], coupling)
                    if c < W[k]:
                        W[k] = c
        V = W
    return best


class Integrand(unittest.TestCase):
    def test_envelope(self):
        xs = np.linspace(0.0, 1.0, 101)
        self.assertTrue(np.allclose(fb.phi_env(xs), true_phi(xs), rtol=0, atol=1e-15))
        xs = np.linspace(0.0, 50.0, 5001)
        e = fb.phi_env(xs)
        self.assertTrue(np.all(e <= true_phi(xs) + 1e-12))          # below the true integrand
        self.assertTrue(np.all(e >= xs - 0.5 - 1e-12))               # above its tangent at 1
        self.assertTrue(np.all(np.diff(e, 2) >= -1e-12))             # convex
        slopes = np.diff(e) / np.diff(xs)
        self.assertTrue(np.all(slopes >= -1e-12) and np.all(slopes <= 1 + 1e-9))
        self.assertAlmostEqual(float(fb.phi_env(1.0)), 0.5, places=15)

    def test_G_vector_matches_scalar(self):
        rng = random.Random(11)
        for _ in range(3000):
            L = rng.choice([0.0, rng.uniform(0, 7)])
            w = rng.choice([0.0, rng.uniform(0, 30), rng.uniform(0, 0.5)])
            self.assertAlmostEqual(float(fb.G(L, w)), fb.G_scalar(L, w), delta=1e-12 * (1 + w))

    def test_psi_convex_monotone_slope_at_most_one(self):
        rng = random.Random(12)
        for _ in range(3000):
            t = rng.uniform(0.005, 3.0)
            a = rng.uniform(0.0, PI)
            U = float(cb.u_elem(a))
            f = lambda w: fb.psi_scalar(t, a, w, U)
            w1, w2 = sorted((rng.uniform(0, 40), rng.uniform(0, 40)))
            self.assertLessEqual(f(0.5 * (w1 + w2)), 0.5 * (f(w1) + f(w2)) + 1e-12)
            self.assertLessEqual(f(w1), f(w2) + 1e-12)
            self.assertLessEqual(f(w2) - f(w1), (w2 - w1) * (1 + 1e-9) + 1e-12)   # Psi' <= 1
            t2 = t + rng.uniform(0, 0.5)
            self.assertGreaterEqual(f(w2) + 1e-12, fb.psi_scalar(t2, a, w2, U))
            a2 = min(PI, a + rng.uniform(0, 0.5))
            self.assertGreaterEqual(f(w2) + 1e-12, fb.psi_scalar(t, a2, w2, float(cb.u_elem(a2))))
            # vector and scalar agree
            self.assertAlmostEqual(float(fb.psi(t, a, w2, U)), f(w2), delta=1e-12 * (1 + w2))


class Radial(unittest.TestCase):
    def test_newton_radial_values(self):
        prev = PI
        for Mh in (0.05, 0.3, 0.7, 1.0, 1.5, 3.0):
            r = fb.newton_radial(Mh)
            self.assertAlmostEqual(r["F"], fb.radial_F_quadrature(r), delta=1e-9)
            self.assertLess(r["F"], prev)
            prev = r["F"]
            self.assertLess(r["F"], PI / (1 + Mh * Mh) + 1e-12)            # beats the cone
            self.assertAlmostEqual(r["C"] * (1 + r["P"] ** 2) ** 2 / r["P"], 1.0, places=12)
            self.assertAlmostEqual(fb._z_of_p(r["P"], r["C"]), Mh, places=10)
        self.assertGreater(fb.newton_radial(0.05)["F"], 3.0)
        F1 = fb.newton_radial(1.0)["F"]
        self.assertTrue(1.15 < F1 < 1.20, F1)
        for Mh, best in fb.BEST_KNOWN.items():                             # nonradial bodies are better
            self.assertGreater(fb.newton_radial(Mh)["F"], best)

    def test_radial_area_profile(self):
        r = fb.newton_radial(1.0)
        A = fb.radial_area_fn(r)
        self.assertAlmostEqual(A(0.0), PI, delta=1e-9)
        self.assertAlmostEqual(A(1.0), PI * r["r0"] ** 2, delta=1e-12)
        vals = [A(x) for x in np.linspace(0, 1, 201)]
        self.assertTrue(all(x >= y - 1e-15 for x, y in zip(vals, vals[1:])))


class DynamicProgramme(unittest.TestCase):
    def test_matches_scalar_brute_force(self):
        for Mh in (1.0, 2.0):
            for kind in ("elem", "bogosel", "disk"):
                for cpl in (True, False):
                    if kind == "disk" and cpl:
                        continue
                    ref = brute_dp(Mh, 5, 30, fb.U_KINDS[kind], cpl)
                    got = fb.dp(Mh, 5, 30, fb.U_KINDS[kind], cpl)["dp_value"]
                    self.assertAlmostEqual(got, ref, delta=1e-12 * max(1.0, ref),
                                           msg=f"M={Mh} {kind} {cpl}")

    def test_paths_of_real_bodies_cost_at_most_their_F(self):
        N, Mg = 20, 1600
        for Mh in (0.7, 1.0, 2.0):
            rad = fb.newton_radial(Mh)
            for name, prof, val in (("radial", fb.radial_area_fn(rad), rad["F"]),
                                    ("cone", fb.cone_area_fn(Mh), PI / (1 + Mh * Mh))):
                for kind, cpl in (("elem", True), ("bogosel", True), ("disk", False)):
                    pc = fb.path_cost(Mh, N, Mg, fb.U_KINDS[kind], prof, cpl)
                    self.assertTrue(pc["monotone"])
                    self.assertEqual(pc["start_index"], Mg)
                    self.assertLessEqual(pc["cost"], val + 1e-9, f"{Mh} {name} {kind}")
                    self.assertGreater(pc["cost"], 0.3 * val)
                    d = fb.dp(Mh, N, Mg, fb.U_KINDS[kind], cpl)["dp_value"] if name == "radial" else None
                    if d is not None:
                        self.assertLessEqual(d, pc["cost"] + 1e-12)

    def test_disk_programme_approximates_newton_from_below(self):
        rad = fb.newton_radial(1.0)
        d = fb.dp(1.0, 20, 1600, fb.u_disk, coupling=False)["dp_value"]
        self.assertLessEqual(d, rad["F"] + 1e-9)
        self.assertGreater(d, 0.8 * rad["F"])

    def test_ordering(self):
        N, Mg = 10, 800
        e_c = fb.dp(1.0, N, Mg, fb.u_elem, True)["dp_value"]
        e_u = fb.dp(1.0, N, Mg, fb.u_elem, False)["dp_value"]
        b_c = fb.dp(1.0, N, Mg, fb.u_bogosel, True)["dp_value"]
        self.assertGreaterEqual(e_c + 1e-12, e_u)
        self.assertGreaterEqual(b_c + 1e-12, e_c)
        self.assertLess(b_c, fb.BEST_KNOWN[1.0])
        self.assertTrue(np.all(fb.u_bogosel(cb.area_grid(Mg)) <= cb.u_elem(cb.area_grid(Mg))))

    def test_tall_limit_respects_certified_record(self):
        # min F(M) <= J_inf(record body) / M^2, so M^2 * bound must stay below the record.
        Mh = 20.0
        b = fb.dp(Mh, 10, 800, fb.u_elem, True)["dp_value"]
        self.assertLess(Mh * Mh * b, cb.RECORD_HI)
        self.assertGreater(b, 0.0)

    def test_quick_main_runs(self):
        import tempfile, json, os
        with tempfile.TemporaryDirectory() as d:
            fb.main(["--out-dir", d, "--quick"])
            with open(os.path.join(d, "finite_results.json")) as fh:
                res = json.load(fh)
            self.assertEqual(res["summary"]["consistency"], "ok", res["summary"]["consistency"])


if __name__ == "__main__":
    unittest.main()
