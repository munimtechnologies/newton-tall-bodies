# Desk check of arm 12s before its first run (2026-12-03)

SPDX-License-Identifier: CC-BY-4.0. Made with AI agents working in MV2's name; no human expert has checked it.

Arm 12s (PREREG-FINITE-SPLIT.md, finite_split.py, test_finite_split.py) was written on 2026-12-03 by a run with
no shell, so none of it has executed. Before it takes a slot on shared compute, a second run read it line by line
against the published programme finite_bound.py (fetched from main at v0.9.5) and the published results file
results12/finite_results.json. This note records what was checked. It changes no pre-registered file, gate or
prediction. It is a reading, not a run: only the runs can pass the gates.

## Soundness of Lemma F7 as coded

1. **Credit only where the decomposition holds.** The drop decomposition x = e_i + x0 + f_(i+1) with
   x0 = max(0, a_(j-1) - a_k) is exact only when the index drop d = j - k is at least 2. For d = 0 (true drop
   e + f - h, smaller than e + f) and d = 1 (x0 = 0) the charged rate is 0, and `psi_and_slope` returns slope 0 at
   w = 0 (masked explicitly; phi'(0) = phi(0) = 0 as well). Those cells earn no credit, so the d <= 1 case where
   the docstring's decomposition fails is never credited. The code is sound here. The docstring is loose.
2. **Tangent line.** Psi is the max of G(U, w) (a perspective at fixed U) and G(t w + 2a, w) (the jointly convex
   perspective composed with an affine map), so it is convex in w. The returned slope is the derivative of the
   larger branch. At a tie it is branch 1's derivative, which is a subgradient of the max there. The branch-2
   derivative t phi(x) + phi'(x)(1 - t x) was re-derived by hand: d/dw (w/L) = 2a/L^2 and 1 - t x = 2a/L.
3. **Slope range.** 0 <= s <= 1 holds because t x = t w / L <= 1. For x > 1 the branch-2 slope is 1 - t/2 with
   t < 1/x < 1. On [0, 1] it is linear in u = t x, between phi'(x) <= 1 and x^2/(1 + x^2) <= 1.
4. **Node credit.** e_n + f_n = a_(j_n) - a_(j_n - 1) >= hmin for j_n >= 1, and a_0 = 0 makes j_n = 0 creditless
   (hs[0] = 0). The DP minimises over one bit per node, so it charges min(s_(n-1), s_n) hmin, which is at most
   s_(n-1) f_n + s_n e_n. Node 0 (e_0) and the top cell's f are never credited, which can only lower the bound.
5. **Band and cap.** phi(x) - (x - 1/2) = (x - 1)^2 / (2 (1 + x^2)) >= 0 on [0, 1] (re-derived from
   phi = x^3/(1 + x^2)), so a transition with d > B = ceil((cap + dt Umax / 2)/hmin) + 2 costs more than cap on
   its own. Every value on an optimal path below cap is a partial sum of nonnegative terms, so it is below cap as
   well. Capping the states and dropping banded transitions therefore leave min(value, cap) bit-for-bit unchanged.

## Will the gates be able to pass?

- **X1 (exact reproduction).** With split=False, hs = 0, so every credit term is `finite + 0.0` or `inf + 0.0`.
  Slopes are finite everywhere (no 0 * inf = NaN), V1 equals V0 after the first step, and each candidate is the
  same `V[d:] + dt * psi(...)` with the same operands as `finite_bound.dp`. psi is computed with the same
  `fb.G(t * w + 2.0 * a, w)` expression. The unit test compares with `assertEqual` on small grids. The X1 check
  against the published 0.90706658508219 uses a 1e-12 relative tolerance, which absorbs any last-bit `pow`
  difference between numpy builds (the published value came from numpy 2.5.5; the compete image pins 2.1.3).
- **Published lookup.** `published_dp` reads `res["heights"][str(Mh)]["runs"]` and matches U, N, Mg and coupling.
  The published file was checked on 2026-12-03: its height keys are "0.7", "1.0", "1.5", "3.0", U is a string,
  coupling a JSON boolean, and height "1.0" holds bogosel (100, 8000, coupled) dp_value 0.90706658508219 and
  disk (100, 8000, uncoupled) 1.1442077598811382. X1 and the split_ge_arm12 checks will find their references.
- **Path recomputation.** The DP's slopes and `slope_one` call the same vectorised function, so they choose the
  same branch except at ties within one ulp. The costs differ only by scalar versus vector `pow`, which the 1e-12
  tolerance covers.
- **Tests (Z0).** The brute force enumerates exactly the DP's search space (paths from index Mg, nonincreasing,
  bit 0 at node 0, every top cell). test_band_and_cap's `max_band < 400` should hold with room to spare: using
  Umax <= 2 pi and a near-uniform grid (spacing about pi/400), B is at most about 240 at height 0.7 and about 170
  at height 3. A strongly non-uniform area grid would shrink hmin and raise B, and the test would catch that. Estimated wall time for Z0 is 2 to 5 minutes, most
  of it in test_known_bodies (twelve (20, 1600) programmes with the band).

## The one real problem found: the code is not on main

The 2026-12-03 01:05Z run's commit (v0.9.6: finite_split.py, test_finite_split.py, PREREG-FINITE-SPLIT.md,
run_queue_1204.sh, run_from_repo.py with plans finite-split-A/B) was never processed by the publish lane: main
still ends at v0.9.5 (eabdfc9). `run_from_repo.py` downloads main when a job starts and waits at most about an
hour for the needed files. If compete jobs newton-finite-split-a-v1 / -b-v1 started before the commit landed,
they would stop with "GAVE UP: missing [...]". The commit is re-filed unchanged in the same release as this note.
A job that gave up is a failed lane, not a failed gate: no claim either way, and it gets re-filed as -v2.
