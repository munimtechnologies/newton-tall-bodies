# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Tests for floor_verify_finite.py (arm 12w, PREREG-FLOOR-VERIFY-FINITE.md, gate Y0).

Exact references use fractions.Fraction: every double is an exact rational, so the exact charge, the exact right
derivative and an exact brute force over all index paths of a tiny grid can be computed without rounding."""
import itertools
import json
import math
import os
import random
import tempfile
import unittest
from fractions import Fraction as Fr

import numpy as np

import coupled_bound as cb
import finite_bound as fb
import finite_split as fs
import floor_verify_finite as fvf


# ---------------------------------------------------------------------------------------------
# exact references
# ---------------------------------------------------------------------------------------------
def G_ex(L, x):
    if x <= 0:
        return Fr(0)
    if L <= 0:
        return x
    if x <= L:
        return x ** 3 / (L * L + x * x)
    return x - L / 2


def phi_ex(y):
    return y ** 3 / (1 + y * y) if y <= 1 else y - Fr(1, 2)


def dphi_ex(y):
    return (y ** 4 + 3 * y * y) / (1 + y * y) ** 2 if y <= 1 else Fr(1)


def charge_ex(x, a, U, t1, dt, coupling):
    g = G_ex(U * dt, x)
    if coupling:
        g = max(g, G_ex(t1 * x + 2 * a * dt, x))
    return g


def rslope_ex(x, a, U, t1, dt, coupling):
    """Right derivative in x of the exact cell charge at x (x > 0)."""
    if x <= 0:
        return Fr(0)
    L1 = U * dt
    s1 = dphi_ex(x / L1) if L1 > 0 else Fr(1)
    if not coupling:
        return s1
    L2 = t1 * x + 2 * a * dt
    y = x / L2
    s2 = t1 * phi_ex(y) + dphi_ex(y) * (1 - t1 * y)
    if L1 < L2:
        return s1
    if L1 > L2:
        return s2
    return max(s1, s2)


def grid(Mh, N, Mg, kind):
    a = cb.area_grid(Mg)
    am1 = np.concatenate(([0.0], a[:-1]))
    U = np.asarray(fb.U_KINDS[kind](a), dtype=float)
    t = fb.height_grid(Mh, N)
    return a, am1, U, t


# ---------------------------------------------------------------------------------------------
class DirectedPieces(unittest.TestCase):
    def test_G_phi_dphi_are_tight_lower_bounds(self):
        rng = random.Random(12)
        for _ in range(3000):
            L = rng.choice([rng.uniform(0, 1e-3), rng.uniform(0, 1), rng.uniform(0, 10)])
            x = rng.choice([rng.uniform(0, 1e-3), rng.uniform(0, 1), rng.uniform(0, 10)])
            lo = float(fvf.G_lo(np.array([L]), np.array([x]))[0])
            ex = G_ex(Fr(L), Fr(x))
            self.assertLessEqual(Fr(lo), ex)
            self.assertGreaterEqual(lo, float(ex) * (1 - 1e-12) - 1e-300)
            y = rng.uniform(0, 3)
            for f_lo, f_ex in ((fvf.phi_lo, phi_ex), (fvf.dphi_lo, dphi_ex)):
                v = float(f_lo(np.array([y]))[0])
                e = f_ex(Fr(y))
                self.assertLessEqual(Fr(v), e)
                self.assertGreaterEqual(v, float(e) * (1 - 1e-12) - 1e-300)

    def test_charge_and_slope_on_grid_transitions(self):
        rng = random.Random(7)
        cases = [(0.7, 100, 8000, "elem"), (1.0, 200, 16000, "elem"), (1.5, 10, 800, "disk"),
                 (3.0, 50, 4000, "elem"), (1.0, 12, 960, "elem"), (0.7, 7, 700, "disk")]
        close_slopes = total = 0
        for Mh, N, Mg, kind in cases:
            a, am1, U, t = grid(Mh, N, Mg, kind)
            for _ in range(250):
                i = rng.randrange(N)
                t0, t1 = float(t[i]), float(t[i + 1])
                dt_lo, dt_up = float(fvf.dn(t1 - t0)), float(fvf.up(t1 - t0))
                dt_ex = Fr(t1) - Fr(t0)
                j = rng.randrange(2, Mg + 1)
                top = rng.random() < 0.25
                k = 0 if top else rng.randrange(0, j - 1)
                for cpl in (True, False):
                    if top:
                        x_lo = x_hi = np.array([am1[j]])
                        x_ex = Fr(float(am1[j]))
                    else:
                        x_lo = np.maximum(fvf.dn(np.array([am1[j] - a[k]])), 0.0)
                        x_hi = fvf.up(np.array([am1[j] - a[k]]))
                        x_ex = Fr(float(am1[j])) - Fr(float(a[k]))
                    c = float(fvf.charge_lo_x(x_lo, np.array([a[j]]), np.array([U[j]]), t1, dt_up, cpl)[0])
                    s = float(fvf.slope_lo_x(x_lo, x_hi, np.array([a[j]]), np.array([U[j]]), t1, dt_lo, dt_up,
                                             cpl)[0])
                    ce = charge_ex(x_ex, Fr(float(a[j])), Fr(float(U[j])), Fr(t1), dt_ex, cpl)
                    se = rslope_ex(x_ex, Fr(float(a[j])), Fr(float(U[j])), Fr(t1), dt_ex, cpl)
                    self.assertLessEqual(Fr(c), ce)
                    self.assertGreaterEqual(c, float(ce) * (1 - 1e-12) - 1e-300)
                    self.assertGreaterEqual(s, 0.0)
                    self.assertLessEqual(Fr(s), se)
                    total += 1
                    if s >= float(se) * (1 - 1e-9):
                        close_slopes += 1
        self.assertGreaterEqual(close_slopes, 0.99 * total)

    def test_zero_drop_costs_nothing(self):
        x = np.array([0.0, -1e-9])
        self.assertTrue(np.all(fvf.charge_lo_x(x, np.array([1.0, 1.0]), np.array([5.0, 5.0]), 0.5, 0.01) == 0.0))
        self.assertTrue(np.all(fvf.slope_lo_x(x, x, np.array([1.0, 1.0]), np.array([5.0, 5.0]), 0.5, 0.0099, 0.01)
                               == 0.0))


class BandIsSound(unittest.TestCase):
    def test_transitions_just_outside_the_band_cost_at_least_the_cap(self):
        for Mh, N, Mg, kind, cap in ((1.0, 100, 8000, "elem", 1.24), (0.7, 200, 16000, "elem", 1.65),
                                     (3.0, 10, 800, "elem", 0.36)):
            a, am1, U, t = grid(Mh, N, Mg, kind)
            hmin_lo = float(fvf.dn(np.min(np.diff(a))))
            umax = float(np.max(U))
            for i in (0, N // 2, N - 2):
                t0, t1 = float(t[i]), float(t[i + 1])
                dt_up = float(fvf.up(t1 - t0))
                B = fvf.band_f(dt_up, hmin_lo, umax, cap, Mg)
                if B >= Mg:
                    continue
                dt_ex = Fr(t1) - Fr(t0)
                for k in (0, 1, (Mg - B - 1) // 2, Mg - B - 1):
                    j = k + B + 1
                    if j > Mg:
                        continue
                    x = Fr(float(am1[j])) - Fr(float(a[k]))
                    for cpl in (True, False):
                        self.assertGreaterEqual(charge_ex(x, Fr(float(a[j])), Fr(float(U[j])), Fr(t1), dt_ex, cpl),
                                                Fr(cap))


class MatchesPublishedProgramme(unittest.TestCase):
    def test_small_grids_all_settings(self):
        for Mh, N, Mg, kind in ((1.0, 10, 800, "elem"), (0.7, 8, 640, "elem"), (3.0, 12, 960, "disk"),
                                (1.5, 10, 800, "bogosel")):
            a = cb.area_grid(Mg)
            U = np.asarray(fb.U_KINDS[kind](a), dtype=float)
            cap = fs.upper_reference(Mh) + fs.CAP_MARGIN if kind != "disk" else fb.newton_radial(Mh)["F"] + 0.1
            for cpl in ((False,) if kind == "disk" else (True, False)):
                for split in (True, False):
                    pub = fs.dp_split(Mh, N, Mg, U, cpl, split, cap=cap, band=True)["dp_value"]
                    mine = fvf.dp_verify_finite(Mh, N, Mg, U, cpl, split, cap=cap, keep_path=False)
                    v = mine["value_directed"]
                    self.assertLessEqual(abs(v - pub), 1e-11 * max(1.0, abs(pub)), (Mh, kind, cpl, split))
                    self.assertLessEqual(v, pub * (1 + 1e-13) + 1e-15, (Mh, kind, cpl, split))
                    self.assertFalse(mine["hit_cap"])

    def test_uncorrected_matches_finite_bound_dp(self):
        Mh, N, Mg = 1.0, 10, 800
        a = cb.area_grid(Mg)
        U = np.asarray(fb.U_KINDS["elem"](a), dtype=float)
        ref = fb.dp(Mh, N, Mg, lambda _a: U, True)["dp_value"]
        v = fvf.dp_verify_finite(Mh, N, Mg, U, True, False, cap=None, keep_path=False)["value_directed"]
        self.assertLessEqual(abs(v - ref), 1e-11 * max(1.0, ref))
        self.assertLessEqual(v, ref * (1 + 1e-13))


class BruteForce(unittest.TestCase):
    def brute(self, Mh, N, Mg, kind, cpl, split):
        a, am1, U, t = grid(Mh, N, Mg, kind)
        hc = Fr(fvf.hc_of(a)) if split else Fr(0)
        A = [Fr(float(x)) for x in a]
        AM1 = [Fr(float(x)) for x in am1]
        UU = [Fr(float(x)) for x in U]
        T = [Fr(float(x)) for x in t]
        best = None
        for i_top in range(N):
            for tail in itertools.combinations_with_replacement(range(Mg, -1, -1), i_top):
                path = [Mg] + list(tail)
                costs, slopes = [], []
                for n in range(i_top):
                    j, k = path[n], path[n + 1]
                    dt = T[n + 1] - T[n]
                    x = max(Fr(0), AM1[j] - A[k])
                    costs.append(charge_ex(x, A[j], UU[j], T[n + 1], dt, cpl))
                    slopes.append(rslope_ex(x, A[j], UU[j], T[n + 1], dt, cpl))
                j = path[i_top]
                dt = T[i_top + 1] - T[i_top]
                costs.append(charge_ex(AM1[j], A[j], UU[j], T[i_top + 1], dt, cpl))
                slopes.append(rslope_ex(AM1[j], A[j], UU[j], T[i_top + 1], dt, cpl))
                base = sum(costs)
                for bits in itertools.product((0, 1), repeat=i_top):
                    bb = [0] + list(bits)
                    cr = sum((hc if path[n] >= 1 else 0) * (slopes[n] if bb[n] == 1 else slopes[n - 1])
                             for n in range(1, i_top + 1))
                    v = base + cr
                    if best is None or v < best:
                        best = v
        return best

    def test_exact_brute_force_on_tiny_grids(self):
        for Mh, N, Mg, kind in ((1.0, 4, 8, "elem"), (0.7, 3, 7, "elem"), (3.0, 4, 6, "elem")):
            a = cb.area_grid(Mg)
            U = np.asarray(fb.U_KINDS[kind](a), dtype=float)
            for cpl in (True, False):
                for split in (True, False):
                    ex = self.brute(Mh, N, Mg, kind, cpl, split)
                    v = fvf.dp_verify_finite(Mh, N, Mg, U, cpl, split, cap=None, keep_path=True)["value_directed"]
                    self.assertLessEqual(Fr(v), ex, (Mh, cpl, split))
                    self.assertGreaterEqual(v, float(ex) * (1 - 1e-12), (Mh, cpl, split))


class RunAndPath(unittest.TestCase):
    def test_floor4_rounds_down(self):
        self.assertEqual(fvf.floor4(1.39697626), 1.3969)
        self.assertEqual(fvf.floor4(0.15128331), 0.1512)
        self.assertLessEqual(fvf.floor4(0.9310997), 0.9310997)

    def test_main_quick_writes_results(self):
        with tempfile.TemporaryDirectory(prefix="mv2-fvf-test-") as d:
            rc = fvf.main(["floor_verify_finite.py", d, "quick"])
            with open(os.path.join(d, "floor_verify_finite_results.json")) as fh:
                res = json.load(fh)
        self.assertEqual(rc, 0, res["summary"]["gates"])
        self.assertEqual(res["summary"]["gates"], "ok")
        self.assertEqual(len(res["runs"]), len(fvf.PLANS["quick"]))
        for r in res["runs"]:
            self.assertTrue(r["ok"], r["checks"])
            self.assertTrue(math.isfinite(r["value_directed"]))


if __name__ == "__main__":
    unittest.main()
