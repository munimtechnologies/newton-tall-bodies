# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Gate F0b for arm 12 (AMENDMENT-10.md): the radial-values test of test_finite_bound.py,
with its one wrong hand-guessed threshold replaced by an independent inequality, and with the
assertions that never ran (they sat after the failing line) restored.

Written 2026-11-29, after the Dell run showed 10 of 11 tests passing and
test_newton_radial_values failing at  assertGreater(newton_radial(0.05)["F"], 3.0)  (got 2.98838).
That 3.0 was a hand guess (the flat-disk value pi is 3.1416). The independent check below uses
only the fact that Newton's radial body is optimal among radial concave bodies, so its F cannot
exceed that of any truncated cone of the same height.
"""
import math
import unittest

import numpy as np

import finite_bound as fb

PI = math.pi


def truncated_cone_F(Mh, r0):
    """F of u = Mh on |x| <= r0, linear down to 0 at |x| = 1 (concave, 0 <= u <= Mh)."""
    s = Mh / (1.0 - r0)
    return PI * (r0 * r0 + (1.0 - r0 * r0) / (1.0 + s * s))


def best_cone_F(Mh):
    return min(truncated_cone_F(Mh, r0) for r0 in np.linspace(0.0, 0.9995, 4000))


class RadialB(unittest.TestCase):
    def test_newton_radial_values_b(self):
        prev = PI
        for Mh in (0.05, 0.3, 0.7, 1.0, 1.5, 3.0):
            r = fb.newton_radial(Mh)
            self.assertAlmostEqual(r["F"], fb.radial_F_quadrature(r), delta=1e-9)
            self.assertLess(r["F"], prev)
            prev = r["F"]
            self.assertLess(r["F"], PI / (1 + Mh * Mh) + 1e-12)
            self.assertAlmostEqual(r["C"] * (1 + r["P"] ** 2) ** 2 / r["P"], 1.0, places=12)
            self.assertAlmostEqual(fb._z_of_p(r["P"], r["C"]), Mh, places=10)
            # Independent check: optimal among radial bodies, so not above the best truncated cone.
            cone = best_cone_F(Mh)
            self.assertLessEqual(r["F"], cone + 1e-9)
            if Mh <= 0.05:
                # at very small height a truncated cone is nearly optimal (hand value 2.9884 at
                # r0 = 0.95), so the radial value must sit just below it
                self.assertGreater(r["F"], 0.98 * cone)
        # the restored assertions that sat after the failing line in test_finite_bound.py
        F1 = fb.newton_radial(1.0)["F"]
        self.assertTrue(1.15 < F1 < 1.20, F1)
        for Mh, best in fb.BEST_KNOWN.items():
            self.assertGreater(fb.newton_radial(Mh)["F"], best)

    def test_small_height_value_is_below_flat_disk(self):
        F = fb.newton_radial(0.05)["F"]
        self.assertLess(F, PI)
        self.assertGreater(F, 2.9)


if __name__ == "__main__":
    unittest.main()
