# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for floor_verify_split.py (arm 10w, PREREG-FLOOR-VERIFY-SPLIT.md, gate W0).

They check, against exact rational arithmetic, that the directed slope is below a subgradient of the cell integrand
at the charged rate (and within 1e-11 of it away from branch ties), that Lemma 7's tangent inequality holds with the
directed charge and slope on random cells and random true drops, that hc is below every spacing; that the programme
with split=False reproduces floor_verify.dp_verify and with split=True agrees with coupled_split.dp_split within
1e-11 in all eight settings on two grids; that it matches an exact rational brute force over every index path with
the closed-form node credit on tiny grids; and that the quick plan runs and passes its checks."""
import itertools
import math
import random
import tempfile
import unittest
from fractions import Fraction as F

import numpy as np

import coupled_bound as cb
import coupled_split as cs
import floor_verify as fv
import floor_verify_split as fw

PI = math.pi
SETTINGS = ((True, True), (False, False), (True, False), (False, True))


def U_on(kind, M):
    return np.asarray(cb.U_KINDS[kind](cb.area_grid(M)), dtype=float)


def exact_phi(t1, aj, Uj, w, coupling):
    """phi(w) = w^3 / min(U, t1 w + 2 a)^2 in exact rational arithmetic (0 for w <= 0)."""
    if w <= 0:
        return F(0)
    den = F(float(Uj))
    if coupling:
        den = min(den, F(float(t1)) * w + 2 * F(float(aj)))
    return w ** 3 / den ** 2


def exact_charge(t0, t1, aj, ajm1, ak, Uj, coupling=True):
    drop = F(float(ajm1)) - F(float(ak))
    if drop <= 0:
        return F(0)
    dt = F(float(t1)) - F(float(t0))
    return dt * exact_phi(t1, aj, Uj, drop / dt, coupling)


def exact_slope(t0, t1, aj, ajm1, ak, Uj, coupling=True):
    """A subgradient of phi at the charged rate, in exact arithmetic: the derivative of the branch that attains the
    max (the larger of the two at a tie, which is the largest subgradient there)."""
    drop = F(float(ajm1)) - F(float(ak))
    if drop <= 0:
        return F(0)
    dt = F(float(t1)) - F(float(t0))
    w = drop / dt
    U = F(float(Uj))
    g1 = 3 * w * w / (U * U)
    if not coupling:
        return g1
    q = F(float(t1)) * w + 2 * F(float(aj))
    g2 = w * w * (q + 4 * F(float(aj))) / q ** 3
    if U < q:
        return g1
    if U > q:
        return g2
    return max(g1, g2)


def random_cells(rng, N, M, kind, samples, dmax=60):
    a = cb.area_grid(M)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = U_on(kind, M)
    t = cb.time_grid(N)
    for _ in range(samples):
        i = rng.randrange(N)
        k = rng.randrange(M + 1)
        j = min(M, k + rng.randrange(0, dmax))
        yield float(t[i]), float(t[i + 1]), a, am1, U, j, k


class HcIsBelowEverySpacing(unittest.TestCase):
    def test_hc(self):
        for M in (12, 1000, 8000, 32000):
            a = cb.area_grid(M)
            hc = fw.hc_of(a)
            self.assertGreater(hc, 0.0)
            self.assertTrue(all(F(float(a[j])) - F(float(a[j - 1])) > F(hc) for j in range(1, M + 1)))


class SlopeLowerBound(unittest.TestCase):
    def test_slope_below_exact_subgradient_and_tight(self):
        rng = random.Random(5)
        branches = {"U": 0, "coupling": 0}
        for (N, M) in ((10, 300), (37, 1000), (100, 4000)):
            for kind in ("elem", "bogosel"):
                for coupling in (True, False):
                    for t0, t1, a, am1, U, j, k in random_cells(rng, N, M, kind, 250):
                        dt_up = float(fv.up(t1 - t0))
                        lo = float(fw.slope_lo(am1[j], a[k], a[j], U[j], t1, dt_up, coupling))
                        ex = exact_slope(t0, t1, a[j], am1[j], a[k], U[j], coupling)
                        self.assertGreaterEqual(lo, 0.0)
                        self.assertLessEqual(F(lo), ex, (N, M, kind, coupling, j, k))
                        if ex > 0:
                            drop = F(float(am1[j])) - F(float(a[k]))
                            q = F(float(t1)) * drop / (F(float(t1)) - F(float(t0))) + 2 * F(float(a[j]))
                            near_tie = coupling and abs(F(float(U[j])) - q) <= F(1, 10 ** 9) * q
                            if not near_tie:
                                self.assertGreaterEqual(F(lo), ex * (1 - F(1, 10 ** 11)), (N, M, kind, coupling, j, k))
                            if coupling:
                                branches["U" if F(float(U[j])) < q else "coupling"] += 1
        self.assertGreater(branches["U"], 20)
        self.assertGreater(branches["coupling"], 20)

    def test_slope_matches_coupled_split_reference(self):
        rng = random.Random(6)
        for t0, t1, a, am1, U, j, k in random_cells(rng, 50, 3000, "bogosel", 400):
            for coupling in (True, False):
                dt_up = float(fv.up(t1 - t0))
                lo = float(fw.slope_lo(am1[j], a[k], a[j], U[j], t1, dt_up, coupling))
                ref = cs.edge_slope(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
                self.assertLessEqual(abs(lo - ref), 1e-11 * max(ref, 1e-300) + 1e-300)

    def test_slope_vectorised_equals_scalar(self):
        M, N = 500, 20
        a = cb.area_grid(M)
        am1 = np.concatenate(([0.0], a[:-1]))
        U = U_on("bogosel", M)
        t1, t0 = 0.55, 0.5
        dt_up = float(fv.up(t1 - t0))
        d = 7
        for coupling in (True, False):
            vec = fw.slope_lo(am1[d:], a[:M + 1 - d], a[d:], U[d:], t1, dt_up, coupling)
            for k in range(0, M + 1 - d, 37):
                sc = float(fw.slope_lo(am1[k + d], a[k], a[k + d], U[k + d], t1, dt_up, coupling))
                self.assertEqual(vec[k], sc)

    def test_zero_and_negative_drops_cost_nothing(self):
        a = cb.area_grid(100)
        am1 = np.concatenate(([0.0], a[:-1]))
        U = U_on("elem", 100)
        for j in range(0, 101):
            for k in (j, max(0, j - 1)):
                self.assertEqual(float(fw.slope_lo(am1[j], a[k], a[j], U[j], 0.5, 0.1)), 0.0)
                self.assertEqual(float(fw.credit_lo(am1[j], a[k], a[j], U[j], 0.5, 0.1, 1e-4)), 0.0)


class TangentInequality(unittest.TestCase):
    def test_directed_tangent_line_below_exact_cell_cost(self):
        # Lemma 7: Delta phi(x / Delta) >= c + s (x - x0) for every true drop x >= x0, with the directed c and s.
        rng = random.Random(7)
        exercised = 0
        for (N, M, kind) in ((12, 400, "elem"), (40, 2000, "bogosel"), (100, 8000, "bogosel")):
            for coupling in (True, False):
                for t0, t1, a, am1, U, j, k in random_cells(rng, N, M, kind, 120):
                    dt_up = float(fv.up(t1 - t0))
                    c_lo = F(float(fv.charge_lo(am1[j], a[k], a[j], U[j], t1, dt_up, coupling)))
                    s_lo = F(float(fw.slope_lo(am1[j], a[k], a[j], U[j], t1, dt_up, coupling)))
                    x0 = max(F(0), F(float(am1[j])) - F(float(a[k])))
                    dt = F(float(t1)) - F(float(t0))
                    h = F(float(a[1]))
                    for extra in (F(0), h / 3, h, 2 * h, F(rng.random()) * 5 * h, x0 / 2):
                        x = x0 + extra
                        lhs = dt * exact_phi(t1, a[j], U[j], x / dt, coupling)
                        self.assertGreaterEqual(lhs, c_lo + s_lo * (x - x0), (N, M, kind, coupling, j, k, extra))
                        exercised += s_lo > 0
        self.assertGreater(exercised, 500)


class MatchesOtherProgrammes(unittest.TestCase):
    def test_split_off_reproduces_floor_verify(self):
        for (N, M) in ((10, 200), (24, 720)):
            for kind in ("elem", "bogosel"):
                U = U_on(kind, M)
                for coupling, constraints in SETTINGS:
                    ref = fv.dp_verify(N, M, U, coupling=coupling, constraints=constraints)["value_directed"]
                    got = fw.dp_verify_split(N, M, U, coupling=coupling, constraints=constraints,
                                             split=False)["value_directed"]
                    self.assertLessEqual(abs(got - ref), 1e-13 * max(1.0, ref), (N, M, kind, coupling, constraints))

    def test_eight_settings_two_grids_vs_coupled_split(self):
        compared = 0
        for (N, M) in ((10, 200), (24, 720)):
            for kind in ("elem", "bogosel"):
                U = U_on(kind, M)
                for coupling, constraints in SETTINGS:
                    ref = cs.dp_split(N, M, U, coupling, constraints)["dp_value"]
                    if ref >= cs.CAP_SPLIT:
                        continue
                    got = fw.dp_verify_split(N, M, U, coupling=coupling, constraints=constraints)
                    v = got["value_directed"]
                    self.assertLessEqual(abs(v - ref), 1e-11 * max(1.0, ref), (N, M, kind, coupling, constraints))
                    compared += 1
        self.assertGreater(compared, 8)

    def test_split_never_below_uncorrected_directed(self):
        for kind in ("elem", "bogosel"):
            U = U_on(kind, 1200)
            for coupling, constraints in SETTINGS:
                p = fw.dp_verify_split(24, 1200, U, coupling=coupling, constraints=constraints,
                                       split=False)["value_directed"]
                q = fw.dp_verify_split(24, 1200, U, coupling=coupling, constraints=constraints)["value_directed"]
                self.assertGreaterEqual(q, p - 1e-13)
                if p < fw.CAP_W:
                    self.assertGreater(q, p)             # the credit is not empty

    def test_uncoupled_unconstrained_below_continuum(self):
        U = U_on("elem", 4000)
        v = fw.dp_verify_split(60, 4000, U, coupling=False, constraints=False, keep_path=False)["value_directed"]
        p = fv.dp_verify(60, 4000, U, coupling=False, constraints=False, keep_path=False)["value_directed"]
        self.assertLessEqual(v, cb.elementary_closed_form() + 1e-12)
        self.assertGreater(v, p)
        self.assertGreater(v, 0.88)


class BruteForce(unittest.TestCase):
    def _brute(self, N, M, U, coupling, constraints):
        a = cb.area_grid(M)
        am1 = np.concatenate(([0.0], a[:-1]))
        hc = F(fw.hc_of(a))
        t = cb.time_grid(N)
        best = None
        for inner in itertools.combinations_with_replacement(range(M + 1), N - 1):
            path = [M] + sorted(inner, reverse=True) + [0]
            total, slopes, ok = F(0), [], True
            for i in range(N):
                j, k = path[i], path[i + 1]
                t0, t1 = float(t[i]), float(t[i + 1])
                if not cb.edge_feasible(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(am1[k]),
                                        constraints):
                    ok = False
                    break
                total += exact_charge(t0, t1, a[j], am1[j], a[k], U[j], coupling)
                slopes.append(exact_slope(t0, t1, a[j], am1[j], a[k], U[j], coupling))
            if not ok:
                continue
            total += sum(hc * min(slopes[i - 1], slopes[i]) for i in range(1, N))
            if best is None or total < best:
                best = total
        return best

    def test_exact_brute_force_on_tiny_grids(self):
        below_cap = 0
        for (N, M) in ((4, 12), (5, 16)):
            a = cb.area_grid(M)
            for kind in ("elem", "bogosel"):
                U = np.asarray(cb.U_KINDS[kind](a), dtype=float)
                for coupling, constraints in ((True, True), (False, False), (True, False)):
                    ex = self._brute(N, M, U, coupling, constraints)
                    self.assertIsNotNone(ex)
                    below_cap += ex < F(fw.CAP_W)
                    target = min(ex, F(fw.CAP_W))
                    got = fw.dp_verify_split(N, M, U, coupling=coupling, constraints=constraints)
                    v = F(got["value_directed"])
                    self.assertLessEqual(v, target, (N, M, kind, coupling, constraints))
                    self.assertGreaterEqual(v, target * (1 - F(1, 10 ** 11)), (N, M, kind, coupling, constraints))
                    rec = cs.recompute_split(N, M, U, got["path_idx"], got["bits"], coupling, constraints)
                    self.assertTrue(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"], rec)
                    self.assertTrue(rec["bits_ends_ok"])
        self.assertGreater(below_cap, 0)


class RunAndPath(unittest.TestCase):
    def test_path_and_bits_cost_the_value(self):
        for kind, N, M, cpl, con in (("elem", 30, 1500, True, True), ("bogosel", 40, 2400, True, True),
                                     ("elem", 25, 1000, False, False), ("bogosel", 20, 900, True, False)):
            U = U_on(kind, M)
            r = fw.dp_verify_split(N, M, U, coupling=cpl, constraints=con)
            path, bits = r["path_idx"], r["bits"]
            self.assertEqual(len(path), N + 1)
            self.assertEqual(len(bits), N + 1)
            self.assertTrue(all(x >= y for x, y in zip(path, path[1:])))
            rec = cs.recompute_split(N, M, U, path, bits, cpl, con)
            self.assertTrue(rec["feasible"] and rec["starts_at_top"] and rec["ends_at_zero"], rec)
            self.assertTrue(rec["bits_ends_ok"], bits)
            self.assertLessEqual(r["value_directed"], rec["cost"] * (1 + 1e-12))
            self.assertAlmostEqual(rec["cost"], r["value_directed"], delta=1e-11 * max(1.0, r["value_directed"]))
            self.assertEqual(fw.dp_verify_split(N, M, U, coupling=cpl, constraints=con,
                                                keep_path=False)["value_directed"], r["value_directed"])

    def test_quick_plan_runs_and_passes_its_checks(self):
        cache = {}
        res = {"runs": [fw.run_one(k, N, M, c, q, cache) for k, N, M, c, q in fw.PLANS["quick"]]}
        for r in res["runs"]:
            self.assertTrue(r["ok"], r["checks"])
            self.assertLess(r["value_directed"], PI / 2)
        s = fw.summarise(res, "quick")
        self.assertEqual(s["gates"], "ok")
        self.assertTrue(s["S0"])

    def test_every_plan_has_a_soundness_run_and_known_dp_values(self):
        for name, plan in fw.PLANS.items():
            self.assertTrue(any(not c and not k for _, _, _, c, k in plan), name)
        for key in fw.PLANS["W"]:
            self.assertIn(key, fw.PUBLISHED_DP)

    def test_main_quick_writes_results(self):
        with tempfile.TemporaryDirectory(prefix="mv2-floor-verify-split-test-") as tmp:
            rc = fw.main(["floor_verify_split.py", tmp, "quick"])
            self.assertEqual(rc, 0)

    def test_floor3_rounds_down(self):
        self.assertEqual(fw.floor3(1.4595811276208430), 1.459)
        self.assertEqual(fw.floor3(1.4408527883787940), 1.440)
        self.assertEqual(fw.floor3(1.4599999999), 1.459)


if __name__ == "__main__":
    unittest.main()
