# Arm 12s: the node-split correction for the finite-height floors (pre-registration)

MV2, Munim, Inc. (mv2@munimtech.com). Written 2026-12-03 by AI agents working in MV2's name (engineering run
20261203T010530Z) before any run of the code below. No human has checked this argument. Text CC BY 4.0, code
Apache-2.0. **The run that wrote this file had no shell: `finite_split.py` and `test_finite_split.py` are committed
unexecuted, desk-checked only.** Gate Z0 is their first execution.

## 0. Why

Arm 12 (FINITE-BOUND.md, graded in GRADE-RUN12-FINAL.md and GRADE-F0C.md) proved the first lower bounds for
Newton's classical problem of least resistance at finite height M: min F >= 1.3656, 0.9070, 0.4991, 0.1466 at
M = 0.7, 1, 1.5, 3 with Bogosel's maximal-perimeter theorem (1.3317, 0.8903, 0.4914, 0.1447 without it), grid
100 heights x 8,000 areas. The best known bodies (Wachsmuth, arXiv:2511.09177) are 1.5455, 1.1377, 0.6999.

The same discretisation loss that arm 10c removed at infinite height (PREREG-COUPLED-SPLIT.md, Lemma 7;
GRADE-COUPLED-SPLIT.md: 1.442 -> 1.459) is present here. Lemma F3 charges every cell for the smallest drop its two
area cells allow, so along any path the charged drops fall short of the true drop by about one area cell per height
step (FINITE-BOUND.md, "Grid loss": N pi / Mg = 0.039 of area at every published grid, because Mg = 80 N). That is
why arm 12's floors gained 0.020 and then 0.010 per grid doubling and why a geometric extrapolation of them is not
trustworthy. Arm 12s gives that loss back analytically.

## 1. Lemma F7 (node-split charge, finite height)

Notation as in FINITE-BOUND.md: u concave on the unit disk, 0 <= u <= M, m = max u, A(t) = |{u >= t}| on [0, m],
heights t_i = i M / N, Delta = M / N, area grid a_0 = 0 < a_1 < ... < a_Mg (coupled_bound.area_grid), a_(-1) = 0,
j_i the smallest index with a_(j_i) >= A(t_i) (for t_i <= m). Psi_i(w) = Psi(t_(i+1), a_(j_i), w) with perimeter
bound U(a_(j_i)); by Lemma F2 it is convex and nondecreasing in w with Psi_i(0) = 0.

Let i* be the cell that holds the top (m in [t_(i*), t_(i*+1)]). For a cell i < i* put x0_i = max(0, a_(j_i - 1) -
a_(j_(i+1))) and s_i = a subgradient of Psi_i at x0_i / Delta; for the top cell put x0_(i*) = a_(j_(i*) - 1) and
s_(i*) = a subgradient of Psi_(i*) at x0_(i*) / Delta. Let hc be a lower bound for every spacing a_j - a_(j-1),
j >= 1, and hs(j) = hc for j >= 1, hs(0) = 0.

**Lemma F7.** F(u) >= sum_(i <= i*) Delta Psi_i(x0_i / Delta) + sum_(n = 1..i*) hs(j_n) min(s_(n-1), s_n).

*Proof.* Lemma F3 gives, for a cell below the top, cost_i >= Delta Psi_i(x_i / Delta) with the true drop
x_i = A(t_i) - A(t_(i+1)), and for the top cell (steps 1-3 of its chain) cost_(i*) >= Delta Psi_(i*)(A(t_(i*)) /
Delta). Write e_n = A(t_n) - a_(j_n - 1) >= 0 and f_n = a_(j_n) - A(t_n) >= 0 (minimality of j_n); then
e_n + f_n = a_(j_n) - a_(j_n - 1) >= hs(j_n), also when j_n = 0 (both sides 0). For a cell below the top with
a_(j_i - 1) >= a_(j_(i+1)), x_i = e_i + x0_i + f_(i+1); otherwise x0_i = 0 and we may take s_i = 0 (Psi_i'(0+) = 0:
phi'(0) = phi(0) = 0), so in both cases convexity (the tangent line at x0_i / Delta lies below Psi_i) gives
cost_i >= Delta Psi_i(x0_i / Delta) + s_i (e_i + f_(i+1)). For the top cell, A(t_(i*)) = x0_(i*) + e_(i*) and the
same tangent line gives cost_(i*) >= Delta Psi_(i*)(x0_(i*) / Delta) + s_(i*) e_(i*). Sum over the cells, drop
s_0 e_0 >= 0, and regroup by nodes: node n (1 <= n <= i*) carries s_(n-1) f_n + s_n e_n >= min(s_(n-1), s_n)(e_n + f_n)
>= hs(j_n) min(s_(n-1), s_n), because both slopes are >= 0 (Psi_i is nondecreasing). The contributions A(m) and
heights above m are inside the top-cell chain of Lemma F3. QED.

The minimum over the split at each node is linear, so it is attained at an end: one bit per node says which
neighbouring cell takes the node's spacing. The dynamic programme `dp_split` minimises the right-hand side over the
top cell, every nonincreasing index path and every bit vector (state = area index x bit). Its value is a lower bound
for every admissible u, because every body's own index path, top cell and best bits are among those minimised over.

**Subgradients used.** Psi = max(G(U, w), G(t w + 2a, w)). Branch 1 has slope phi'(w / U); branch 2, by the chain
rule on the perspective, has slope t phi(x) + phi'(x)(1 - t x), x = w / (t w + 2a), where 1 - t x = 2a / (t w + 2a)
>= 0. phi'(x) = (x^4 + 3x^2) / (1 + x^2)^2 on [0, 1] and 1 beyond (phi is C^1). The code takes the slope of the
branch with the larger computed value. At an exact tie both are subgradients. At a near tie mis-decided by rounding,
the tangent line of the other branch lies below Psi up to the size of that rounding error (Psi(w) >= g_b(w) >=
g_b(w0) + s_b (w - w0) for every branch b, and g_b(w0) differs from Psi(w0) only by the mis-decided amount), which the
safety margin below covers. Every slope lies in [0, 1] (phi(x) <= x phi'(x)).

**Band and cap (speed only).** Every value is reported as min(value, cap), cap = (upper reference of the height) +
0.1. The upper reference is min(Wachsmuth's value, Newton's radial value, pi / (1 + M^2)) as in finite_bound.py, or
Newton's radial value for the disk check. A transition whose index drop d satisfies (d - 1) hmin - Delta Umax / 2 >=
cap costs at least cap on its own, because phi(x) >= x - 1/2 for all x >= 0 gives G(L, w) >= w - L/2. Credits and
earlier values are >= 0, so such transitions are skipped: B = ceil((cap + Delta Umax / 2) / hmin) + 2. Neither
changes a value below the cap, and a run that reaches the cap fails its checks.

**Rounding.** As in arm 12: float64 with the written rounding argument of FINITE-BOUND.md and the relative safety
factor 1e-9. The credit adds one product hs x slope per node (relative error a few ulp each), and hc is the smallest
float spacing nudged down by 1e-12. A directed-rounding re-check, like arms 10v/10w at infinite height, is future work
and is not claimed here.

## 2. Code

`finite_split.py` imports `finite_bound.py` (unchanged) and computes Psi with exactly the same calls, so with
split=False its programme is arm 12's programme (gate X1 and a unit test check bit-for-bit equality). Plans:

- **A** (about 1-2 h on one core): X1 = arm 12's bogosel run at M = 1, grid (100, 8000), uncorrected, which must
  reproduce the dp_value in results12/finite_results.json to a relative 1e-12. Then, at each M in 0.7, 1, 1.5, 3 on
  the grid (100, 8000) with the correction: the disk check (perimeter of the centred disk, no coupling; S1), the
  elementary floor and the Bogosel floor.
- **B** (about 3-5 h on one core): the Bogosel floor with the correction on the grid (200, 16000) at all four heights.
- **quick**: a small smoke plan, never graded.

Each run recomputes its optimal path with the scalar functions of finite_bound.py, and charges Newton's radial body
and the cone along their own index paths three ways: plain (Lemma F3), split (Lemma F7, best bits) and jensen (the
true drops).

## 3. Gates (a claim needs every gate that applies)

- **Z0**: `python -m unittest -v test_finite_split` passes at the commit that runs, run by run_from_repo.py before the
  plan. 12 tests: the slope against central differences, the tangent-line inequality on 40,000 random points
  (ties included), slopes in [0, 1], split=False equal to finite_bound.dp bit for bit, band and cap leave the value
  unchanged, an exhaustive brute force over every top cell, path and bit vector on three tiny grids, path
  recomputation, plain <= split <= jensen <= true F for Newton's radial body and the cone at four heights, the same
  chain on 60 random nonincreasing area profiles, and S1 on a small grid.
- **X1** (plan A): the uncorrected programme reproduces arm 12's published dp_value at M = 1 to a relative 1e-12.
- **S1** (plan A, soundness): with the disk perimeter and no coupling, the corrected value stays at or below Newton's
  radial value (closed form) at every height. Newton's radial body is admissible for that relaxation and Jensen is
  an equality for it, so a correction that over-credits would show up here first.
- **K1** (every run): path recomputed within a relative 1e-12; path monotone, starting at the top index, bit 0 = 0;
  for both reference bodies plain <= split <= jensen <= true F (+1e-9); the value is below both bodies' split charges;
  no cap reached; for elementary and Bogosel runs the bound is below the upper reference; a corrected run is not
  below arm 12's published value on the same grid.

If Z0, X1 or S1 fails, no plan's value is claimed, the article stays as it is and the failure is reported. If a K1
check fails, that run is not claimed.

## 4. Predictions (exploratory, graded but not gates)

- **PS1**: plan A, Bogosel, M = 1: corrected floor >= 0.915 (arm 12: 0.9070). Expected about 0.92-0.93: the lost
  area is about 0.039 and the slope of Psi along the optimal path is about 0.3-0.6 at this height.
- **PS2**: plan A: the gain over arm 12 is positive at all four heights and larger at M = 0.7 than at M = 3 (taller
  bodies cross each area cell with smaller rates x, where phi' ~ 3x^2 is small).
- **PS3**: plan A: the disk check is at least 97% of Newton's radial value at M = 0.7, 1 and 1.5 (arm 12 uncorrected at M = 1:
  1.144207759 against 1.1775, 97.2%; at M = 3 it was about 6.6% below).
- **PS4**: plan B minus plan A, Bogosel at M = 1, lies in [0, 0.010].
- **PS5**: after both plans, the best Bogosel floor at M = 1 is at least 0.81 x 1.137729313 = 0.9216.

## 5. What happens with the result

A pass raises the finite-height floors. They go into the finite-height article (not yet published; draft in the
engineering work folder) as its headline values, with arm 12's values kept as the first evaluation, and into
CITATION.cff and the manuscript. A failure of S1 would mean Lemma F7 or its code is wrong. It would also be a reason
to re-read Lemma 7 at infinite height (REVIEW-LEMMA7.md), although that lemma passed its own S0 check.

## 6. Prior work (checked 2026-12-03)

No published lower bound on the minimal resistance at any finite height was found (searches logged in the article
draft and GRADE-RUN12-FINAL.md). The closest work: Wachsmuth arXiv:2511.09177 (best bodies, upper bounds only),
Buttazzo's survey arXiv:2511.01041 (no lower bound on the minimal value), Lokutsievskiy-Wachsmuth-Zelikin
arXiv:2009.12128 (structure and the infinite-height limit), Bogosel arXiv:2402.05648 (the perimeter theorem used as
stated).
