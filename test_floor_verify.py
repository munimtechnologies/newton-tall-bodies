# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for floor_verify.py (arm 10v, PREREG-FLOOR-VERIFY.md).

They check the directed-rounding helpers and the cell charge against exact rational arithmetic, the band against
exact charges just outside it, the programme against the published coupled_bound.dp in all eight settings, and
against an exact brute force over every index path on tiny grids."""
import itertools
import math
import random
import tempfile
import unittest
from fractions import Fraction as F

import numpy as np

import coupled_bound as cb
import floor_verify as fv


def exact_charge(t0, t1, aj, ajm1, ak, Uj, coupling=True):
    """Lemma 6's cell charge in exact rational arithmetic on the given doubles."""
    drop = F(float(ajm1)) - F(float(ak))
    if drop <= 0:
        return F(0)
    dt = F(float(t1)) - F(float(t0))
    w = drop / dt
    den = F(float(Uj))
    if coupling:
        den = min(den, F(float(t1)) * w + 2 * F(float(aj)))
    return dt * w ** 3 / den ** 2


class DirectedHelpers(unittest.TestCase):
    def test_bracket_basic_operations(self):
        rng = random.Random(1)
        for _ in range(3000):
            x = rng.uniform(1e-6, 10.0) * 10.0 ** rng.randint(-3, 3)
            y = rng.uniform(1e-6, 10.0) * 10.0 ** rng.randint(-3, 3)
            xs, ys = np.float64(x), np.float64(y)
            for comp, exact in ((xs * ys, F(x) * F(y)), (xs + ys, F(x) + F(y)), (xs - ys, F(x) - F(y)),
                                (xs / ys, F(x) / F(y))):
                self.assertLessEqual(F(float(fv.dn(comp))), exact)
                self.assertGreaterEqual(F(float(fv.up(comp))), exact)

    def test_dn_up_on_arrays(self):
        x = np.array([1.0, 2.5, 1e-300, 7.0])
        self.assertTrue(np.all(fv.dn(x) < x))
        self.assertTrue(np.all(fv.up(x) > x))


class ChargeLowerBound(unittest.TestCase):
    def _check_grid(self, N, M, kind, coupling, rng, samples):
        a = cb.area_grid(M)
        am1 = np.concatenate(([0.0], a[:-1]))
        U = np.asarray(cb.U_KINDS[kind](a), dtype=float)
        t = cb.time_grid(N)
        for _ in range(samples):
            i = rng.randrange(N)
            k = rng.randrange(M + 1)
            j = min(M, k + rng.randrange(0, 60))
            t0, t1 = float(t[i]), float(t[i + 1])
            dt_up = float(fv.up(t1 - t0))
            self.assertGreaterEqual(F(dt_up), F(t1) - F(t0))
            lo = float(fv.charge_lo(am1[j], a[k], a[j], U[j], t1, dt_up, coupling))
            ex = exact_charge(t0, t1, a[j], am1[j], a[k], U[j], coupling)
            self.assertLessEqual(F(lo), ex, (N, M, kind, i, j, k))
            self.assertGreaterEqual(F(lo), ex * (1 - F(1, 10 ** 12)), (N, M, kind, i, j, k))
            ref = cb.edge_cost(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(U[j]), coupling)
            self.assertLessEqual(abs(lo - ref), 1e-12 * max(ref, 1e-300) + 1e-300)

    def test_charge_is_a_tight_lower_bound(self):
        rng = random.Random(2)
        for (N, M) in ((10, 300), (37, 1000), (100, 4000)):
            for kind in ("elem", "bogosel"):
                for coupling in (True, False):
                    self._check_grid(N, M, kind, coupling, rng, 250)

    def test_charge_vectorised_equals_scalar(self):
        M, N = 500, 20
        a = cb.area_grid(M)
        am1 = np.concatenate(([0.0], a[:-1]))
        U = cb.u_elem(a)
        t1, t0 = 0.55, 0.5
        dt_up = float(fv.up(t1 - t0))
        d = 7
        vec = fv.charge_lo(am1[d:], a[:M + 1 - d], a[d:], U[d:], t1, dt_up)
        for k in range(0, M + 1 - d, 37):
            sc = float(fv.charge_lo(am1[k + d], a[k], a[k + d], U[k + d], t1, dt_up))
            self.assertEqual(vec[k], sc)

    def test_zero_and_negative_drops_cost_nothing(self):
        a = cb.area_grid(100)
        am1 = np.concatenate(([0.0], a[:-1]))
        U = cb.u_elem(a)
        for j in range(1, 101):
            for k in (j, j - 1):
                self.assertEqual(float(fv.charge_lo(am1[j], a[k], a[j], U[j], 0.5, 0.1)), 0.0)


class BandIsSound(unittest.TestCase):
    def test_transitions_just_outside_the_band_cost_at_least_the_cap(self):
        rng = random.Random(3)
        for (N, M, kind) in ((20, 1000, "elem"), (50, 4000, "bogosel"), (200, 16000, "elem")):
            a = cb.area_grid(M)
            am1 = np.concatenate(([0.0], a[:-1]))
            U = np.asarray(cb.U_KINDS[kind](a), dtype=float)
            hmin = float(fv.dn(np.min(np.diff(a))))
            umax = float(np.max(U))
            t = cb.time_grid(N)
            for i in sorted(set([0, N - 1] + [rng.randrange(N) for _ in range(6)])):
                t0, t1 = float(t[i]), float(t[i + 1])
                B = fv.band_v(float(fv.up(t1 - t0)), hmin, umax, fv.CAP_V, M)
                if B >= M:
                    continue
                for d in (B + 1, B + 2):
                    for k in [0, M - d] + [rng.randrange(0, M - d + 1) for _ in range(20)]:
                        j = k + d
                        if j > M:
                            continue
                        ex = exact_charge(t0, t1, a[j], am1[j], a[k], U[j], True)
                        self.assertGreaterEqual(ex, F(fv.CAP_V), (N, M, kind, i, d, k))

    def test_band_wider_than_published_programme(self):
        # cap 2.0 > 1.75, so the band must not be narrower than coupled_fine's (computed here the same way).
        for (N, M) in ((100, 8000), (400, 64000), (200, 64000)):
            a = cb.area_grid(M)
            h = cb.A_TOP / M
            dt = 1.0 / N
            umax = 2 * math.pi * cb.UP
            need = (1.75 * umax ** 2 * dt ** 2) ** (1.0 / 3.0)
            b_pub = min(M, int(math.ceil(need / h)) + 2)
            b_new = fv.band_v(float(fv.up(dt)), float(fv.dn(np.min(np.diff(a)))), umax, fv.CAP_V, M)
            self.assertGreaterEqual(b_new, b_pub)
            self.assertLessEqual(b_new, 32767)


class MatchesPublishedProgramme(unittest.TestCase):
    def test_eight_settings_two_grids(self):
        for (N, M) in ((10, 200), (24, 720)):
            a = cb.area_grid(M)
            for kind in ("elem", "bogosel"):
                U = np.asarray(cb.U_KINDS[kind](a), dtype=float)
                for coupling in (True, False):
                    for constraints in (True, False):
                        ref = cb.dp(N, M, lambda arr: U, coupling, constraints)["dp_value"]
                        got = fv.dp_verify(N, M, U, coupling=coupling, constraints=constraints)
                        v = got["value_directed"]
                        target = min(ref, fv.CAP_V)
                        self.assertLessEqual(v, target * (1 + 1e-13) + 1e-15, (N, M, kind, coupling, constraints))
                        self.assertGreaterEqual(v, target * (1 - 1e-11), (N, M, kind, coupling, constraints))

    def test_uncoupled_unconstrained_below_continuum(self):
        a = cb.area_grid(4000)
        U = cb.u_elem(a)
        v = fv.dp_verify(60, 4000, U, coupling=False, constraints=False, keep_path=False)["value_directed"]
        self.assertLessEqual(v, cb.elementary_closed_form() + 1e-12)
        self.assertGreater(v, 0.70)


class BruteForce(unittest.TestCase):
    def _brute(self, N, M, U, coupling, constraints):
        a = cb.area_grid(M)
        am1 = np.concatenate(([0.0], a[:-1]))
        t = cb.time_grid(N)
        best = None
        for inner in itertools.combinations_with_replacement(range(M + 1), N - 1):
            path = [M] + sorted(inner, reverse=True) + [0]
            total = F(0)
            ok = True
            for i in range(N):
                j, k = path[i], path[i + 1]
                t0, t1 = float(t[i]), float(t[i + 1])
                if not cb.edge_feasible(t0, t1, float(a[j]), float(am1[j]), float(a[k]), float(am1[k]),
                                        constraints):
                    ok = False
                    break
                total += exact_charge(t0, t1, a[j], am1[j], a[k], U[j], coupling)
            if ok and (best is None or total < best):
                best = total
        return best

    def test_exact_brute_force_on_tiny_grids(self):
        for (N, M) in ((4, 12), (5, 16)):
            a = cb.area_grid(M)
            for kind in ("elem", "bogosel"):
                U = np.asarray(cb.U_KINDS[kind](a), dtype=float)
                for coupling, constraints in ((True, True), (False, False), (True, False)):
                    ex = self._brute(N, M, U, coupling, constraints)
                    self.assertIsNotNone(ex)
                    target = min(ex, F(fv.CAP_V))
                    got = fv.dp_verify(N, M, U, coupling=coupling, constraints=constraints)
                    v = F(got["value_directed"])
                    self.assertLessEqual(v, target, (N, M, kind, coupling, constraints))
                    self.assertGreaterEqual(v, target * (1 - F(1, 10 ** 11)), (N, M, kind, coupling, constraints))


class RunAndPath(unittest.TestCase):
    def test_quick_run_checks(self):
        r = fv.run_one("elem", 20, 1000, {})
        self.assertTrue(r["ok"], r["checks"])
        self.assertLess(r["value_directed"], math.pi / 2)

    def test_main_quick_writes_results(self):
        with tempfile.TemporaryDirectory(prefix="mv2-floor-verify-test-") as tmp:
            rc = fv.main(["floor_verify.py", tmp, "quick"])
            self.assertEqual(rc, 0)

    def test_floor3_rounds_down(self):
        self.assertEqual(fv.floor3(1.4424579358612426), 1.442)
        self.assertEqual(fv.floor3(1.4266600833069074), 1.426)
        self.assertLessEqual(fv.floor3(1.4429999999), 1.4429999999)


if __name__ == "__main__":
    unittest.main()
