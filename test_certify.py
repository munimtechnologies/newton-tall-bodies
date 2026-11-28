# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Tests for certify.py (arm 8, AMENDMENT-7.md). No torch; nothing is skipped."""
import math
import unittest
from fractions import Fraction
from unittest import mock

import mpmath
import numpy as np

import certify as ce
import exact_hull as eh


def screwdriver(a):
    a = mpmath.mpf(a)
    return mpmath.pi - 4 * a + 3 * mpmath.pi * a * a / 2 - 4 * a ** 3 / 3


def random_body(rng, n):
    """n >= 3 random admissible points; the first three surround the origin, so the reference
    evaluator exact_hull (whose Qhull helper point sits at the origin) sees every face."""
    pts = [(0.3, 0.0, float(rng.uniform(0.1, 1.0))), (-0.2, 0.25, float(rng.uniform(0.1, 1.0))),
           (-0.2, -0.25, float(rng.uniform(0.1, 1.0)))]
    while len(pts) < n:
        x, y = rng.uniform(-0.9, 0.9, 2)
        if x * x + y * y < 0.81:
            pts.append((float(x), float(y), float(rng.uniform(0.1, 1.0))))
    return pts


def contains(r, value, slack="0"):
    with mpmath.workdps(80):
        v = mpmath.mpf(value)
        s = mpmath.mpf(slack)
        return mpmath.mpf(r["lo"]) - s <= v <= mpmath.mpf(r["hi"]) + s


class _NoOrder:
    """An interval stand-in that refuses to be ordered, like an undecided comparison in
    mpmath 1.4.x (which raises ValueError there; mpmath 1.3.0 returned None)."""

    def __init__(self, x):
        self._mpi_ = x._mpi_

    def _refuse(self, other):
        raise ValueError("interval ordering must not be used")

    __lt__ = __gt__ = __le__ = __ge__ = _refuse


class IntervalSemantics(unittest.TestCase):
    """certify.py relies on 'certainly' comparisons: True only when the whole interval agrees."""

    def test_comparisons(self):
        iv = mpmath.iv
        self.assertTrue(ce.certainly_neg(iv.mpf((-2, -1))))
        self.assertFalse(ce.certainly_neg(iv.mpf((-1, 1))))
        self.assertFalse(ce.certainly_neg(iv.mpf((-1, 0))))
        self.assertTrue(ce.certainly_pos(iv.mpf((1, 2))))
        self.assertFalse(ce.certainly_pos(iv.mpf((0, 2))))

    def test_no_interval_ordering_needed(self):
        # Added before any arm-8 run (addendum to AMENDMENT-7.md): the sign helpers must decide
        # from exact endpoints, so they work under every mpmath version.
        iv = mpmath.iv
        self.assertTrue(ce.certainly_neg(_NoOrder(iv.mpf((-2, -1)))))
        self.assertFalse(ce.certainly_neg(_NoOrder(iv.mpf((-1, 1)))))
        self.assertFalse(ce.certainly_neg(_NoOrder(iv.mpf((-1, 0)))))
        self.assertTrue(ce.certainly_pos(_NoOrder(iv.mpf((1, 2)))))
        self.assertFalse(ce.certainly_pos(_NoOrder(iv.mpf((0, 2)))))
        self.assertFalse(ce.certainly_pos(_NoOrder(iv.mpf((-1, 1)))))

    def test_endpoints_exact(self):
        iv = mpmath.iv
        x = iv.mpf((0.25, 0.75))
        self.assertEqual(ce.lo_frac(x), Fraction(1, 4))
        self.assertEqual(ce.hi_frac(x), Fraction(3, 4))
        old = iv.dps
        iv.dps = 50
        try:
            p = iv.pi
            self.assertLess(ce.lo_frac(p), Fraction(314159265358979323846264338327950288419716939937511, 10 ** 50))
            self.assertGreater(ce.hi_frac(p), Fraction(314159265358979323846264338327950288419716939937510, 10 ** 50))
        finally:
            iv.dps = old

    def test_round_out(self):
        self.assertEqual(ce.round_out(Fraction(1, 3), True, 5), "0.33333")
        self.assertEqual(ce.round_out(Fraction(1, 3), False, 5), "0.33334")
        self.assertEqual(ce.round_out(Fraction(-1, 3), True, 5), "-0.33334")
        self.assertEqual(ce.round_out(Fraction(2), False, 3), "2.000")


class ExactHull2D(unittest.TestCase):
    def test_square_area(self):
        self.assertEqual(ce._hull2d_area2([(0, 0), (2, 0), (2, 2), (0, 2), (1, 1)]), 8)

    def test_exact_points(self):
        pf, pi, D = ce.exact_points([(0.5, -0.25, 1.0), (0.1, 0.0, 0.3), (0.5, -0.25, 1.0)])
        self.assertEqual(len(pf), 2)
        for q, qi in zip(pf, pi):
            for v, vi in zip(q, qi):
                self.assertEqual(Fraction(v), Fraction(vi, D))


class ClosedForms(unittest.TestCase):
    def test_single_cone(self):
        for x, y, z in ((0.0, 0.0, 1.0), (0.53, 0.0, 1.0), (0.3, -0.4, 0.7)):
            r = ce.certify([(x, y, z)])
            with mpmath.workdps(80):
                exact = mpmath.pi * (1 + mpmath.mpf(1.5) * (mpmath.mpf(x) ** 2 + mpmath.mpf(y) ** 2)) / mpmath.mpf(z) ** 2
            self.assertTrue(contains(r, exact), msg=str((r["lo"], r["hi"])))
            self.assertLess(r["width"], 1e-40)

    def test_screwdriver(self):
        for a in (0.3, 0.5300674211893):
            r = ce.certify([(a, 0.0, 1.0), (-a, 0.0, 1.0)])
            with mpmath.workdps(80):
                exact = screwdriver(a)
            self.assertTrue(contains(r, exact), msg=str((r["lo"], r["hi"])))
            self.assertEqual(r["n_t2"], 2)
            self.assertLess(r["width"], 1e-35)

    def test_coplanar_square_is_one_face(self):
        # four exactly coplanar points on z = 0.5 + 0.25 x (margin 0.25 > 0): one T3 face
        pts = [(0.25, 0.25, 0.5625), (-0.25, 0.25, 0.4375), (-0.25, -0.25, 0.4375), (0.25, -0.25, 0.5625)]
        r = ce.certify(pts)
        self.assertEqual(r["n_t3_faces"], 1)
        self.assertEqual(r["t3_float"], 0.25 / 0.0625)
        ex = eh.evaluate(pts)
        self.assertTrue(contains(r, ex["value_str"], "1e-40"))

    def test_near_coplanar_square_is_two_faces(self):
        # one corner raised by 2^-50: the exact hull has two faces; the value moves by ~1e-15 only
        base = [(0.25, 0.25, 0.5625), (-0.25, 0.25, 0.4375), (-0.25, -0.25, 0.4375), (0.25, -0.25, 0.5625)]
        bumped = [(0.25, 0.25, 0.5625 + 2.0 ** -50)] + base[1:]
        r0 = ce.certify(base)
        r1 = ce.certify(bumped)
        self.assertEqual(r1["n_t3_faces"], 2)
        self.assertTrue(r1["faces"]["complete"])
        self.assertLess(abs(float(r1["lo_frac"] - r0["lo_frac"])), 1e-12)


class RandomBodies(unittest.TestCase):
    def test_against_exact_hull(self):
        rng = np.random.default_rng(31)
        for n in (4, 7, 12, 20):
            pts = random_body(rng, n)
            r = ce.certify(pts)
            ex = eh.evaluate(pts)
            self.assertTrue(contains(r, ex["value_str"], "1e-40"), msg=f"n={n}: {r['lo']} {r['hi']} {ex['value_str']}")
            self.assertLess(r["width"], 1e-35)
            self.assertTrue(r["faces"]["complete"])

    def test_dihedral_body(self):
        pts = eh.dihedral_images([(0.5, 0.0, 1.0), (0.6, 0.3, 0.5), (0.85, 0.7, 0.2)], 2)
        r = ce.certify(pts)
        ex = eh.evaluate(pts)
        self.assertTrue(contains(r, ex["value_str"], "1e-40"))

    def test_hidden_points(self):
        a = 0.5300674211893
        r = ce.certify([(a, 0.0, 1.0), (-a, 0.0, 1.0), (0.1, 0.2, 0.3), (-0.4, -0.1, 0.5)])
        with mpmath.workdps(80):
            exact = screwdriver(a)
        self.assertTrue(contains(r, exact))


class RefusesWrongStructure(unittest.TestCase):
    """A wrong proposal must be refused, never certified."""

    BODY = [(0.53, 0.0, 1.0), (-0.53, 0.0, 1.0), (0.9, 0.0, 0.3)]

    def test_body_certifies(self):
        r = ce.certify(self.BODY)
        ex = eh.evaluate(self.BODY)
        self.assertTrue(contains(r, ex["value_str"], "1e-40"))

    def test_missing_rim_piece_is_refused(self):
        # claim the screwdriver's rim structure and ignore the third point's cone near t = 0
        with mpmath.workdps(60):
            e1 = mpmath.nstr(mpmath.pi / 2, 58)
            e2 = mpmath.nstr(3 * mpmath.pi / 2, 58)
        fake = (0, [(0, 1, e1), (1, 0, e2)], "0.1234567891")
        with mock.patch.object(ce, "_rim_events", return_value=fake):
            with self.assertRaises(ce.CertifyError):
                ce.certify(self.BODY)

    def test_shifted_event_is_refused(self):
        start, events, t0 = ce._rim_events(ce.exact_points(self.BODY)[0])
        with mpmath.workdps(60):
            i, j, th = events[0]
            bad = [(i, j, mpmath.nstr(mpmath.mpf(th) + mpmath.mpf("1e-30"), 58))] + events[1:]
        with mock.patch.object(ce, "_rim_events", return_value=(start, bad, t0)):
            with self.assertRaises(ce.CertifyError):
                ce.certify(self.BODY)

    def test_missing_face_is_refused(self):
        rng = np.random.default_rng(32)
        pts = random_body(rng, 10)
        real = ce._upper_planes
        self.assertGreater(len(real(ce.exact_points(pts)[1])), 1)
        with mock.patch.object(ce, "_upper_planes", side_effect=lambda P: real(P)[1:]):
            # a proposal that drops one face plane leaves the face set incomplete: refused
            with self.assertRaises(ce.CertifyError):
                ce.certify(pts)

    def test_false_face_is_dropped(self):
        rng = np.random.default_rng(34)
        pts = random_body(rng, 9)
        real = ce._upper_planes
        bogus = (0, 0, 1, 0)        # the plane z = 0 lies below every point: refuted exactly
        r0 = ce.certify(pts)
        with mock.patch.object(ce, "_upper_planes", side_effect=lambda P: real(P) + [bogus]):
            r1 = ce.certify(pts)
        self.assertEqual(r1["faces"]["refuted_planes"], 1)
        self.assertEqual((r1["lo"], r1["hi"]), (r0["lo"], r0["hi"]))

    def test_exact_hull_faces_support(self):
        rng = np.random.default_rng(35)
        pts = random_body(rng, 25)
        pf, pi, D = ce.exact_points(pts)
        for key in ce._upper_planes(pi):
            self.assertTrue(ce._supports(key, pi))

    def test_no_faces_is_refused(self):
        rng = np.random.default_rng(33)
        pts = random_body(rng, 8)
        with mock.patch.object(ce, "_upper_planes", return_value=[]):
            with self.assertRaises(ce.CertifyError):
                ce.certify(pts)


if __name__ == "__main__":
    unittest.main(verbosity=2)
