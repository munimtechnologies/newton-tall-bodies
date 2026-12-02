#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""AMENDMENT-13 diagnostic (not a gate): how long one verify_poly.polyhedral_value call takes on the first random
body of test_exact_hull.RandomBodies.test_against_verify_poly (seed 22, n = 5, delta = 0.0), at growing polygon
sizes. Arm 7d's stack dumps showed that test inside polyhedral_value for 120 minutes. verify_poly.check makes 51
such calls (3 plain + 3 x 16 rotated) at ns = 8192, 16384 and 32768.

Usage: python diag7e_timing.py CODE_DIR [MAX_NS]
CODE_DIR is the arm 7c worktree (w-push7c). Prints one TIMING line per size and stops after the first call that
takes longer than 600 s, or at MAX_NS (default 32768).
"""
import os
import sys
import time

import numpy as np


def random_body(rng, n):
    """Verbatim logic of test_exact_hull.random_body."""
    pts = []
    while len(pts) < n:
        x, y = rng.uniform(-0.9, 0.9, 2)
        if x * x + y * y < 0.81:
            pts.append((float(x), float(y), float(rng.uniform(0.1, 1.0))))
    return pts


def main(argv):
    if len(argv) < 2:
        print("usage: diag7e_timing.py CODE_DIR [MAX_NS]")
        return 2
    sys.path.insert(0, os.path.abspath(argv[1]))
    import verify_poly as vp
    max_ns = int(argv[2]) if len(argv) > 2 else 32768
    rng = np.random.default_rng(22)
    pts = random_body(rng, 5)
    P = np.array(pts)
    print("BODY n=5 seed=22", pts, flush=True)
    ns = 256
    while ns <= max_ns:
        t0 = time.time()
        v = vp.polyhedral_value(P, 0.0, ns)
        dt = time.time() - t0
        print("TIMING ns=%d seconds=%.2f value=%r" % (ns, dt, v), flush=True)
        if dt > 600:
            print("STOP one call took more than 600 s", flush=True)
            break
        ns *= 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
