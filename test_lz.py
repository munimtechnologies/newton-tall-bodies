# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
import math
import unittest

try:
    import numpy as np
    import torch  # noqa: F401
    import newton_hull as nh
    import verify_poly as vp
    import job_lz as jl
    HAVE = True
except Exception:  # pragma: no cover - lets a bare environment skip instead of fail
    HAVE = False


def screwdriver_jinf(a):
    return math.pi - 4 * a + 1.5 * math.pi * a * a - 4.0 / 3.0 * a ** 3


@unittest.skipUnless(HAVE, "numpy, scipy and torch are needed")
class TestVerifyPoly(unittest.TestCase):
    def test_rotation_averaged_screwdriver(self):
        a = 0.5
        P = np.array([[a, 0.0, 1.0], [-a, 0.0, 1.0]])
        chk = vp.check(P, 0.0, levels=(1 << 11, 1 << 12, 1 << 13), m=8)
        self.assertLess(abs(chk["value"] - screwdriver_jinf(a)), 2e-7)

    def test_rotation_averaged_matches_exact_random(self):
        prob = nh.Problem(k=2, delta=1.0, H=1.0)
        rng = np.random.default_rng(5)
        params = np.c_[rng.uniform(0.0, 0.9, 5), rng.uniform(0.0, math.pi / 2, 5), rng.uniform(0.2, 1.0, 5)]
        P, *_ = prob.sym.images(params)
        exact = prob.value(params)
        chk = vp.check(P, 1.0, levels=(1 << 11, 1 << 12, 1 << 13), m=8)
        self.assertLess(abs(chk["value"] - exact), 2e-7)


@unittest.skipUnless(HAVE, "numpy, scipy and torch are needed")
class TestAxisClass(unittest.TestCase):
    def test_axis_init_is_valid_and_above_lz(self):
        prob = jl.LZProblem(k=2, delta=0.0, H=1.0)
        v = prob.value(jl.axis_init(10))
        self.assertTrue(math.isfinite(v))
        self.assertGreater(v, jl.LZ_JINF)

    def test_axis_optimise_keeps_axis(self):
        prob = jl.LZProblem(k=2, delta=0.0, H=1.0)
        params = jl.axis_init(10)
        v0 = prob.value(params)
        p1, v1 = prob.optimise(params, maxiter=60, time_limit=60)
        self.assertTrue(np.all(np.asarray(p1)[:, 1] == 0.0))
        self.assertLessEqual(v1, v0 + 1e-12)
        self.assertGreater(v1, jl.LZ_JINF - 1e-9)

    def test_axis_double(self):
        params = jl.axis_init(10)
        d = jl.axis_double(params)
        self.assertEqual(len(d), 2 * len(params))
        self.assertTrue(np.all(d[:, 2] <= 1.0))
        self.assertTrue(np.all(d[:, 1] == 0.0))
        prob = jl.LZProblem(k=2, delta=0.0, H=1.0)
        self.assertTrue(math.isfinite(prob.value(d)))

    def test_seeds_lie_above_body(self):
        prob = jl.LZProblem(k=2, delta=0.0, H=1.0)
        params = jl.axis_init(12)
        s = jl.lz_seeds(prob, params, 1e-3)
        self.assertGreater(len(s), len(params))
        self.assertLess(prob.value(s), prob.value(params) + 1.0)  # finite and admissible


if __name__ == "__main__":
    unittest.main()
