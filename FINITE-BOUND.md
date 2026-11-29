# A lower bound for Newton's classical problem at finite height (arm 12)

Written 2026-11-29 at about 12:30 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0 (text), Apache-2.0 (code: `finite_bound.py`, `test_finite_bound.py`).
**No human has checked this argument yet.** None of the code below had run when this file was
committed (the run that wrote it had no shell). The gates and predictions at the end were written
before any run.

## The question

Newton's problem in its classical form: among concave u on the unit disk D with 0 <= u <= M,
minimise

    F(u) = int_D dx / (1 + |grad u|^2).

Newton's radial body is the best radial one, and it is known not to be optimal (Brock, Ferone and
Kawohl, 1996). The best published bodies are numerical (Wachsmuth, arXiv:2511.09177, 2025: for
example F = 1.137729313 at M = 1, against about 1.177 for Newton's radial body). Every number in
that literature is an upper bound: a body and its resistance. Our searches on 2026-11-29 found no
lower bound on min F for any M > 0 beyond trivial ones. This arm proves one with the level-set
method of LOWER-BOUND.md and COUPLED-BOUND.md, adapted to the finite-height integrand.

## Setting

u is concave on D, 0 <= u <= M, not constant (a constant u gives F = pi, above every value below).
Then u > 0 inside D, and grad u = 0 only on the top set T = {u = m}, m = max u (concavity). Put
A(t) = |{u >= t}| for 0 <= t <= m. Level sets {u = t} with t < m have zero area, so A(0) = pi,
A(m) = |T|, and A(t) = |T| + int_t^m int_{u=s} |grad u|^(-1) ds dH^1 is absolutely continuous with
-A'(t) = int_{u=t} g dH^1 for almost every t, where g = 1/|grad u|. Write w(t) = -A'(t), L(t) for
the length of the level line {u = t}, and P(t) for the perimeter of K_t = {u > t}.

## Theorem F1

With phi(x) = x^3/(1 + x^2) for 0 <= x <= 1 and phi(x) = x - 1/2 for x >= 1, G(L, w) = L phi(w/L)
(G(0, w) = w), and any U >= Pmax (the largest perimeter of a convex subset of the disk with given
area; Q(a) = min(4 + 2a, 2 pi) of Lemma 2, or Bogosel's exact value),

    F(u) >= A(m) + int_0^m Psi(t, A(t), w(t)) dt,    Psi(t, a, w) = max( G(U(a), w), G(t w + 2a, w) ).

*Proof.* (1) Coarea on D \ T, where grad u != 0: int_{D\T} f(|grad u|) = int_0^m int_{u=t}
f(|grad u|) / |grad u| dH^1 dt, with f(p) = 1/(1 + p^2). In terms of g = 1/p the inner integrand is
g^3/(1 + g^2). The top set contributes |T| = A(m).
(2) phi is the convex envelope of g^3/(1 + g^2) on [0, inf): that function is convex on
[0, sqrt 3], and x - 1/2 is its tangent at x = 1 and lies below it everywhere, because
g/(1 + g^2) <= 1/2. (This is the classical fact that slopes between 0 and 1 never pay.) So the inner
integral is at least int phi(g) dH^1 >= L phi(w/L) = G(L, w) by Jensen on the level line.
(3) G(L, w) is nonincreasing in L (phi convex, phi(0) = 0), and L <= P(t) <= Pmax(A(t)) <= U(A(t)).
Also P(t) <= t w + 2 A(t) at almost every t: Lemma 4 of COUPLED-BOUND.md (inequality 4c) uses only
concavity, u >= 0 on D and s < t, never the height bound, so it holds verbatim for t < m.
(4) Hence the inner integral is at least max(G(U(A), w), G(t w + 2A, w)). QED.

Check: if the disk perimeter 2 sqrt(pi a) is put in place of U and the coupling term is dropped,
the right-hand side is Newton's own radial functional (level lines are circles with constant g),
and its minimum over area paths is the value of Newton's radial body. So the only losses of the
bound are (a) Pmax instead of the disk perimeter and (b) the coupling term only partly restores it.

## Lemma F2 (properties of Psi)

For fixed t, a: Psi is convex in w, nondecreasing in w, Psi(0) = 0, and its slope is at most 1.
It is nonincreasing in t and in a (for the U-branch this uses U(a_j) >= Pmax(a_j) >= Pmax(A(t)) and
the monotonicity of the true Pmax, as the review asked, not of U itself).
*Proof.* G(L, w) is a perspective, hence jointly convex in (L, w); composing with the affine map
w -> (t w + 2a, w) keeps convexity; the maximum of convex functions is convex. Slope of the
U-branch: phi' <= 1. Slope of the coupled branch, with c = 2a and x = w/(tw + c):
t phi(x) + c phi'(x)/(tw + c) <= t x + c/(tw + c) = 1, using phi(x) <= x and phi' <= 1. QED.

## Lemma F3 (a finite problem that bounds Theorem F1 from below)

Heights t_i = i M / N (i = 0..N, Delta = M/N), areas 0 = a_0 < ... < a_Mg with a_(Mg-1) < pi < a_Mg
(the grid of `coupled_bound.area_grid`), a_(-1) = 0, and j_i the smallest index with
a_(j_i) >= A(t_i) while t_i <= m.

* Cells below the top. If t_(i+1) <= m: on [t_i, t_(i+1)] we have t <= t_(i+1) and A(t) <= a_j
  (j = j_i), so Psi(t, A, w) >= Psi(t_(i+1), a_j, w); Jensen in time and monotonicity in w give
  cost >= Delta Psi(t_(i+1), a_j, max(0, a_(j-1) - a_k)/Delta) with k = j_(i+1).
* The cell holding the top. If m lies in [t_i, t_(i+1)], put tau = m - t_i <= Delta and
  D = A(t_i) - A(m). Then int_(t_i)^m Psi + A(m) >= tau Psi(D/tau) + A(t_i) - D >= Delta Psi(D/Delta)
  + A(t_i) - D (tau Psi(D/tau) is nonincreasing in tau) >= Delta Psi(A(t_i)/Delta) (slope <= 1, so
  the expression is nonincreasing in D) >= Delta Psi(t_(i+1), a_j, a_(j-1)/Delta).

So F(u) is at least the minimum, over i in 0..N-1 and nonincreasing index paths Mg = j_0 >= j_1 >=
... >= j_i, of the edge costs plus the top cost at step i. `finite_bound.dp` computes that minimum
exactly by dynamic programming over all transitions (no band, no cap). The two constraints of
Lemma 5 are not used (the review found them inert in arm 10).

**Grid loss.** The drop bound a_(j-1) - a_k can understate the true drop by up to one cell per
step, so a path can lose about N pi / Mg of area. The grids keep Mg = 80 N.

## Rounding

As in COUPLED-BOUND.md, with the review's corrections (REVIEW-RESPONSE.md): every cost is a sum
and product of positive terms computed with faithfully rounded operations (at most 1 ulp each);
the one subtraction, w - L/2 with w >= L, loses at most a factor 2 in relative accuracy. Each cost
is therefore within a relative 1e-14 of its exact value, and a sum of at most 100 terms within
2e-12 (there are at most 100 edge costs and one top cost), so the computed minimum is at most (1 + 1e-11) times the exact minimum. We report it times
(1 - 1e-9). Bogosel's bound is evaluated at a + 1e-13, an absolute pad much larger than the 3e-16
area error the review found (R1), and Pmax is nondecreasing. Perimeter bounds carry the upward
nudge 1 + 1e-12 of `coupled_bound`. This is a stated error bound, not interval arithmetic.

## Pre-registered gates and predictions (arm 12; `finite_bound.py --out-dir results12`)

Heights M = 0.7, 1.0, 1.5 (Wachsmuth's table) and 3.0. Grids (N, Mg) = (25, 2000), (50, 4000),
(100, 8000). For each height: elementary and Bogosel bounds with coupling on every grid; on the
finest grid also both without coupling, and the disk check.

* **F0 (tests).** `test_finite_bound.py` passes in full, nothing skipped: the envelope, the
  properties of Lemma F2, Newton's radial value against an independent quadrature (and above the
  published nonradial values), the programme against a scalar brute force on small grids, the cone
  and radial bodies' own paths costing at most their true F, the disk check from below, the
  ordering of the bounds, and the tall-body limit (M^2 times the bound at M = 20 below the
  certified J_inf record), plus a quick end-to-end run.
* **F1 (claimable bound).** F0 passes and the run prints `"consistency": "ok"`: the closed form
  and quadrature of the radial value agree; the radial and cone paths cost at most their true F
  for every U; the disk check is at most Newton's radial value and at least 0.80 of it; no bound
  exceeds the best known body at that height (Wachsmuth's value, the radial value or the cone);
  Bogosel >= elementary; coupled >= uncoupled. Then, after a second agent has tried to break
  Theorem F1 and Lemma F3 and found no error, we claim for each M: min F >= `elem_best` rounded down
  to 4 decimals ("elementary, float programme with a stated rounding margin, no human check") and
  min F >= `bogosel_best` rounded down to 4 decimals ("assuming Bogosel's Theorem 6"). If F1
  fails, nothing is claimed and the failure is reported.
* **Predictions (exploratory, no bearing on F1).** PFa: the Bogosel bound at M = 1 exceeds 0.95.
  PFb: bound / best known is larger at M = 0.7 than at M = 1.5. PFc: coupling adds at least 0.02 to
  the Bogosel bound at M = 1. PFd: the elementary bound increases with the grid at every height.
  PFe: the disk check is within 5% of Newton's radial value at every height.

The wow, if F1 passes with a high ratio: the first proved statement of how much any convex body can
gain on Newton's 1687 radial body at a given height (until now, numerics only).

Run: on any machine with Python 3 and numpy, at the commit that adds this file:
`python -m unittest -v test_finite_bound` then `python finite_bound.py --out-dir results12`.
