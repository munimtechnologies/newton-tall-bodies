# Amendment 11: gate F0c, the finite-height floor tested on random non-radial bodies

Written 2026-12-01 at about 20:00 UTC by AI agents working in MV2's name, before
`test_finite_bound_random.py` has run anywhere. Licence: CC BY 4.0.

## Why

Both referee reports on arm 12 (`GRADE-RUN12-REVIEW.md`, concession 4) found no error in Theorem F1
or Lemmas F2-F3, but said that the repository's own tests cover only radial bodies, and that the
brute-force check shares the cost functions with the code it checks. They asked for a random-body
test before any further finite-height claim. Until gate F0c passes, the finite-height numbers in
`results12/` stay "computations, not claimed bounds" (`GRADE-RUN12-FINAL.md`).

## The test

`test_finite_bound_random.py` builds 27 concave, piecewise-linear, NON-radial bodies on the unit disk,
u = min(cap, min_i (c_i - g_i . x)) with c_i >= |g_i| (so u >= 0 on the disk): 10 pyramids, 8 ridges
(two nearly opposite planes, so every level set is a thin strip, the regime where the perimeter
bound U is closest to tight), 8 tangent-plane wedges (each plane is 0 at a point of the rim), and a
48-sided polygonal cone. For these bodies A(t), the perimeter P(t) of {u > t} and the drag F(u) are
computed exactly (half-plane clipping and an exact disk-polygon intersection), independently of
`finite_bound.py` and `coupled_bound.py`. It checks:

1. **Geometry:** the disk-polygon helper against closed forms (half-planes, rotated strips, an
   inscribed triangle, polygons containing or missing the disk); for every body the pieces of the
   disk add to pi within 1e-9, and F(u) and A(t) agree with a 400,000-point Monte Carlo within 0.012
   (more than 4.8 standard deviations).
2. **The two perimeter facts Theorem F1 uses**, at 20 random heights per body (w = -A'(t) by a
   central difference with h = 1e-6, heights near a kink of A skipped, at least 80% used):
   P(t) <= U(A(t)) for the elementary and the Bogosel U, and the coupling inequality
   P(t) <= t w(t) + 2 A(t). For the polygonal cone the coupling inequality is an exact equality
   (inradius rho = 1 - t/s gives t w + 2A = 96 tan(pi/48) rho = P), so it is a sharp test.
3. **Paths:** `finite_bound.path_cost` of each body's own area path, with the coupling, for both U,
   is at most the body's exact F, on the grid (20, 800) and on the production grid (100, 8000).
4. **Programme:** `finite_bound.dp` is never above such a path (9 of the 27 bodies, both U), and the
   Bogosel bound at M = 1 and M = 3 on (20, 800) is below every body of height at most M.

## Gate F0c

F0c passes if `python -m unittest -v test_finite_bound_random` reports OK with all 6 tests run and
nothing skipped. The run also repeats `test_finite_bound_b` (gate F0b) at the same commit.

- **If F0c passes**, the finite-height floors of `results12/stdout.txt` (finest grid, rounded down:
  Bogosel 1.3656, 0.9070, 0.4991, 0.1466 at M = 0.7, 1, 1.5, 3) may be claimed and written up, with
  the failed gate F0, the post-hoc gate F0b, and the dependence of the Bogosel column on Bogosel's
  Theorem 6 stated plainly.
- **If a Geometry test fails**, the fault is in this test file: fix it in a new file, rerun, and
  claim nothing until then.
- **If a perimeter, path or programme test fails**, it is a possible soundness error in arm 12:
  nothing is claimed, and the failure is reported in the open before anything else is done.

## Predictions (exploratory; they do not change the gate)

- **PF0c-1:** all 6 tests pass. 90%.
- **PF0c-2:** on the production grid the smallest margin F - path cost over the 54 (body, U) pairs
  is at least 0.02 (the referees' smallest margins were 0.029 and 0.034). 75%.
- **PF0c-3:** the smallest coupling slack on the polygonal cone has absolute value below 1e-6. 95%.
- **PF0c-4:** the smallest Bogosel slack U(A) - P over all bodies and heights occurs on a ridge body
  (thin strip level sets). 70%.

Made with AI agents working in MV2's name; no human has checked it.
