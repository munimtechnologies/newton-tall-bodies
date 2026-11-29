# Coupling neighbouring level sets: a sharper lower bound at infinite height (arm 10)

Written 2026-11-29 at about 04:30 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0 (text), Apache-2.0 (code: `coupled_bound.py`, `test_coupled_bound.py`).
**No human has checked this argument yet.** None of the code below had run when this file was
committed (the run that wrote it had no shell). The gates and predictions at the end were written
before any run. Arm 9 (LOWER-BOUND.md) had not returned either, so no lower-bound number from any
code had been seen.

## Why

LOWER-BOUND.md proves min J_inf >= S(U)^3 by treating every level line on its own. Its slack sits
where the level sets cannot all be maximal-perimeter polygons at once: a body whose top level sets
are long thin needles (perimeter close to 4) must have fat level sets lower down, because the body
is convex. This file turns that into an inequality and evaluates the resulting bound.

## Setting

As in LOWER-BOUND.md: D is the open unit disk, u: D -> [0, 1] is concave and J_inf(u) = int_D
|grad u|^(-2) dx. Since J_inf(u/m) = m^2 J_inf(u) <= J_inf(u) for m = sup u <= 1, it suffices to
bound J_inf for sup u = 1. For t in (0, 1) put K_t = {u > t} (open, convex, nonempty), A(t) = |K_t|
and P(t) = Per(K_t). Pmax(a) is the largest perimeter of a convex subset of the closed disk with area
a; U is any nondecreasing function with U >= Pmax (we use Q(a) = min(4 + 2a, 2 pi) of Lemma 2, or
Bogosel's exact Pmax, arXiv:2402.05648, Theorem 6).

## Lemma 4 (Minkowski coupling)

For 0 < s < t < 1 and lambda = s/t: K_s contains (1 - lambda) D + lambda K_t. Hence

    A(s) >= (1 - lambda)^2 pi + lambda (1 - lambda) P(t) + lambda^2 A(t),      (4a)
    sqrt(A(s)) >= (1 - lambda) sqrt(pi) + lambda sqrt(A(t)),                    (4b)

and at every t where A is differentiable,

    P(t) <= t (-A'(t)) + 2 A(t).                                                (4c)

*Proof.* If x is in D and y is in K_t, then u((1 - lambda) x + lambda y) >= (1 - lambda) u(x) +
lambda u(y) > lambda t = s, because u >= 0 and u(y) > t. The area of the Minkowski combination is
(1 - lambda)^2 |D| + 2 lambda (1 - lambda) V(D, K_t) + lambda^2 |K_t|. The mixed area of a planar
convex set with the unit disk is half its perimeter, which gives (4a). (4b) is Brunn-Minkowski.
For (4c), write (4a) as A(s) - A(t) >= (1 - lambda) [ (1 - lambda) pi + lambda P(t) - (1 + lambda) A(t) ].
Divide by t - s = (1 - lambda) t and let s -> t: -A'(t) >= (P(t) - 2 A(t)) / t. QED.

For the cone u = 1 - |x| all three are equalities: its level sets are the disks (1 - t) D. The unit
tests check this.

## Lemma 5 (two constraints on the path A)

(i) D(t) = (sqrt(pi) - sqrt(A(t))) / t is nondecreasing on (0, 1]. This is (4b) rearranged.
(ii) A(t) / (1 - t)^2 is nondecreasing on [0, 1). *Proof.* Take x* in D with u(x*) > 1 - eps. For
s < t < 1 - eps and mu = (t - s)/(1 - eps - s), the set (1 - mu) K_s + mu x* lies in K_t (same
concavity argument), so A(t) >= (1 - mu)^2 A(s). Let eps -> 0. QED.

## Theorem 2

For every admissible u with sup u = 1,

    J_inf(u) >= int_0^1 Lam(t, A(t), -A'(t)) dt,    Lam(t, a, w) = w^3 / min(U(a), t w + 2 a)^2,

and the path A satisfies Lemma 5, with A(0) = pi and A(1) = 0.

*Proof.* Steps 1 and 2 of LOWER-BOUND.md give J_inf(u) >= int_0^1 (-A')^3 / L(t)^2 dt, where L(t) is
the length of the level line. L(t) <= P(t) <= Pmax(A(t)) <= U(A(t)), and P(t) <= t(-A') + 2A by (4c).
QED.

The integrand is convex and nondecreasing in w. It is the maximum of w^3/U^2 and h(w) = w^3/(tw + c)^2,
with c = 2a, and h''(w) = 6 c^2 w / (tw + c)^4 >= 0. It is nonincreasing in t and in a.

## Lemma 6 (a finite problem that bounds Theorem 2 from below)

Take times 0 = t_0 < ... < t_N = 1 and areas 0 = a_0 < ... < a_M with a_(M-1) < pi < a_M, and put
a_(-1) = 0. For a path A, let j_i be the smallest index with a_(j_i) >= A(t_i). Then j_0 = M,
j_N = 0, and j_(i+1) <= j_i. On the cell [t_i, t_(i+1)] we have A(t) <= A(t_i) <= a_j (j = j_i), so
P(t) <= min(U(a_j), t_(i+1) w(t) + 2 a_j), with w = -A'. By convexity (Jensen),

    int_cell (-A')^3 / P^2 dt >= Delta_i phi((A(t_i) - A(t_(i+1))) / Delta_i)
                              >= Delta_i phi( max(0, a_(j-1) - a_k) / Delta_i ) =: c_i(j, k),

with k = j_(i+1), phi(w) = w^3 / min(U(a_j), t_(i+1) w + 2 a_j)^2, and A(t_i) > a_(j-1), A(t_(i+1)) <= a_k.
Lemma 5 gives two necessary conditions on each step:
(sqrt(pi) - sqrt(a_j)) / t_i <= (sqrt(pi) - sqrt(a_(k-1))) / t_(i+1) (for i >= 1), and
a_k >= a_(j-1) ((1 - t_(i+1)) / (1 - t_i))^2. So J_inf(u) >= the minimum of sum_i c_i(j_i, j_(i+1))
over index paths from M to 0 that satisfy both conditions. `coupled_bound.dp` computes that minimum
by dynamic programming.

**Band.** A step whose lower drop bound a_(j-1) - a_k is at least d* = (3.3 (2 pi)^2 Delta^2)^(1/3)
costs at least 3.3 on its own, because the denominator is at most 2 pi. The cone already costs pi <
3.3. So the programme only searches steps with j - k <= ceil(d*/h) + 2 (h is the area spacing) and
replaces every value by min(value, 3.3). That can only lower the result. A test checks it against
a full search.

## Rounding

Grid points are doubles and the argument holds for them exactly as they are. Each c_i is computed
with about 12 correctly rounded operations on positive numbers, so its relative error is below 2e-15.
A sum of at most 200 such terms is within a relative 3e-14 of its exact value. The computed minimum
is therefore at most (1 + 1e-12) times the exact minimum of the finite problem. We report the
computed value times (1 - 1e-9). Perimeter bounds are nudged up by a relative 1e-12. Bogosel's
polygon is found at an area at least a(1 + 1e-12), and Pmax is nondecreasing. Feasibility tests are
loosened by a relative 1e-9. All of these can only lower the reported number. This is not interval
arithmetic. It is a stated error bound, and the adversarial check below should test it.

## What we expect, and where it could fail

The bound must stay below the certified record 2.13980345235... (GRADE-RUN8.md). If it does not,
the theorem or the code is wrong. Without coupling and constraints, the programme must reproduce
Corollary 1 (0.92449...) from below, up to grid loss of a few per cent. The cone's and the radial
optimum's index paths must be feasible and cost at most pi and 27 pi/32.

## Pre-registered gates and predictions (arm 10; `coupled_bound.py --out-dir results10`)

* **C0 (tests).** `test_coupled_bound.py` passes in full, nothing skipped. It checks the integrand
  (convexity, monotonicity, exactness on the cone), Bogosel's bound (family points, 1,500 inscribed
  polygons, monotonicity, the small-area expansion 4 + a - a^2/8), Lemma 4's inequality (4a) on the
  level sets of random concave piecewise-linear functions, the banded programme against a full
  search in all eight settings, the cone and radial paths, and Corollary 1 from below.
* **C1 (claimable bound).** C0 passes and the run prints `"consistency": "ok"`. That means the cone
  and radial paths are feasible and below their true values, the uncoupled value lies in
  [0.80, 0.92449...], no run hits the cap, and no coupled bound exceeds the certified record.
  Then, after a second agent has tried to break Lemmas 4-6 and this rounding argument and found no
  error, we claim min J_inf >= `elem_coupled_best`, rounded down to 3 decimals ("elementary: no
  outside theorem; float dynamic programme with a stated rounding margin; no human check"), and
  min J_inf >= `bogosel_coupled_best`, rounded down to 3 decimals ("assuming Bogosel's Theorem 6").
  If C1 fails, nothing is claimed and the failure is reported.
* **Predictions (exploratory, no bearing on C1).** P10a: `elem_coupled_best` > 1.0. P10b: the
  Bogosel value exceeds the elementary one by at least 0.05. P10c: the elementary bound increases
  from grid (50, 4000) to (100, 8000) to (200, 16000). P10d: `bogosel_coupled_best` lies in
  [1.2, 1.8].

Run: `inspiron/run10.sh <commit>` (Inspiron, venv-torch, into results10/, refuses to overwrite) or
the sealed compete job `newton-coupled-v1` (numpy only). If both run, both are reported. C0/C1 are
graded on whichever finishes first.
