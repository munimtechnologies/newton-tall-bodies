# A lower bound for Newton's problem at infinite height

Written 2026-11-29 at about 03:00 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0 (text), Apache-2.0 (code: `lower_bound.py`, `test_lower_bound.py`).
**No human has checked this argument yet.** None of the code below had run when this file was
committed. The predictions in the last section were written before any run.

## Why

Every result in this repository so far is an **upper** bound: an explicit body with a small value.
The best is `lz-free-s0`, with J_inf = 2.1398035 (GRADE-RUN3.md). How far that is from the true
minimum was unknown. We found no published lower bound for the infinite-height problem.
Lokutsievskiy, Wachsmuth and Zelikin (LWZ, Calc. Var. 2022, arXiv:2009.12128) introduce the
problem, prove that a minimiser exists, and give only upper bounds (the cone at most pi, the
radial optimum 27 pi/32 = 2.651, the screwdriver about 2.145, and LZ at 2.140225047120). The
same argument in one line, using perimeter <= 2 pi and Jensen's inequality, gives J_inf >= pi/4 =
0.785, but we found that bound written nowhere either. Here we prove a better one.

## Setting

D is the open unit disk. The admissible class is LWZ's class C-hat with the sign flipped: concave
u: D -> [0, 1]. The functional is

    J_inf(u) = int_D |grad u|^(-2) dx      (+infinity if grad u = 0 on a set of positive measure).

For a in [0, pi], let Pmax(a) be the largest perimeter of a convex subset of the closed disk with
area a.

## Theorem

Let U: [0, pi] -> [4, infinity) be continuous with U(a) >= Pmax(a) for every a. Then every admissible u
satisfies

    J_inf(u) >= S(U)^3,      S(U) = int_0^pi U(a)^(-2/3) da.

**Corollary 1 (elementary).** With U = Q, Q(a) = min(4 + 2a, 2 pi) (Lemma 2),

    min J_inf >= ( (3/2)((2 pi)^(1/3) - 4^(1/3)) + 2 (2 pi)^(-2/3) )^3 = 0.92449...

This is self-contained.

**Corollary 2 (sharp perimeter).** With U = Pmax, given by Bogosel's theorem (below),
min J_inf >= S(Pmax)^3. `lower_bound.py` evaluates this rigorously. Our hand estimate, made before
any run, is about 1.14.

**Check: the radial case is exact.** If every superlevel set is a disk centred at 0, the
perimeter at area a is 2 sqrt(pi a). Put that in place of U and the formula gives
((3/2) pi^(2/3) (4 pi)^(-1/3))^3 = 27 pi/32, which is exactly LWZ's radial optimum. Every
inequality in the proof below is an equality for that body. The unit tests check this.

## Proof

Assume J_inf(u) < infinity, so grad u != 0 almost everywhere. Concave functions are locally
Lipschitz, so the coarea formula applies. For t in (0, 1), let K_t = {u > t}. It is convex, it lies
in the disk, and its area is A(t). L(t) denotes the length H^1({u = t}) of the level line.

1. **Coarea.** J_inf(u) = int_0^1 ( int_{u=t} |grad u|^(-3) dH^1 ) dt. Also, for almost every t,
   -A'(t) = int_{u=t} |grad u|^(-1) dH^1. This holds because |{grad u = 0}| = 0, which also makes A
   absolutely continuous on [0, 1]. A(0) = pi, since a positive-measure zero set {u = 0} would have
   grad u = 0 there. A(1) = 0, since u <= 1.
2. **Hoelder on each level line** (exponents 3 and 3/2):
   int_{u=t} g^(-1) <= ( int_{u=t} g^(-3) )^(1/3) L(t)^(2/3), with g = |grad u|. Hence
   int_{u=t} g^(-3) >= (-A'(t))^3 / L(t)^2.
3. **Perimeter.** For t < max u, {u >= t} is the closure of K_t (concavity), so {u = t} lies in the
   boundary of K_t. Then L(t) <= Per(K_t) <= Pmax(A(t)) <= U(A(t)).
4. **Change of variable.** Put Phi(a) = int_a^pi U(alpha)^(-2/3) d alpha. Phi is Lipschitz,
   because U >= 4. So s(t) = Phi(A(t)) is absolutely continuous, with s(0) = 0, s(1) = Phi(0) = S
   and s'(t) = -A'(t) U(A(t))^(-2/3) >= 0. By steps 1-3,
   J_inf(u) >= int_0^1 (-A')^3 / U(A)^2 dt = int_0^1 s'(t)^3 dt.
5. **Jensen.** On an interval of length 1, int_0^1 (s')^3 dt >= ( int_0^1 s' dt )^3 = S^3.
   (If max u = m < 1 the bound still holds. In fact J_inf(u/m) = m^2 J_inf(u) < J_inf(u).) QED.

## Lemma 2 (elementary perimeter bound)

*If K is a convex subset of the closed unit disk with area a, then Per(K) <= min(4 + 2a, 2 pi).*

Per(K) <= 2 pi, since perimeter is monotone under inclusion of convex sets. Let p, q be the ends
of a diameter of K, with length d <= 2. K lies in the slab between the lines through p and q
perpendicular to pq. If a point of K stuck out past q, its distance to p would exceed d.
Let w be the width of K perpendicular to pq. Then K lies in a d-by-w rectangle, so
Per(K) <= 2d + 2w. The points of K farthest from the line pq on either side form, with p and q,
two triangles in K with disjoint interiors and total area d w / 2. So a >= d w / 2, and
Per(K) <= f(d) = 2d + 4a/d. The isodiametric inequality gives a <= pi d^2 / 4, so
d >= 2 sqrt(a/pi). Because f is convex in d, its largest value on [2 sqrt(a/pi), 2] is at an end:
max(4 + 2a, (4/sqrt(pi) + 2 sqrt(pi)) sqrt(a)). For a <= pi - 2 the first term is the larger
(2x^2 - 5.8017x + 4 > 0 for x = sqrt(a) <= 1.0685 < 1.128). For a >= pi - 2, 4 + 2a >= 2 pi. Either
way, Per(K) <= min(4 + 2a, 2 pi). QED.

With Q, the integral splits at a = pi - 2. The first part is int_0^(pi-2) (4 + 2a)^(-2/3) da =
(3/2)((2 pi)^(1/3) - 4^(1/3)) = 0.386804, and the second is 2 (2 pi)^(-2/3) = 0.587368. So
S = 0.974172 and S^3 = 0.924499 (hand computation; the code checks it in interval arithmetic).

## Lemma 3 (Bogosel's maximal perimeter)

Bogosel, *A reverse isoperimetric inequality for convex shapes with inclusion constraint*
(arXiv:2402.05648, J. Math. Anal. Appl. 2024), Theorem 6: for A in (0, pi), the convex subset of the
unit disk with area A and largest perimeter is a polygon inscribed in the circle with m sides.
Here (m-1) sin(2 pi/(m-1)) < 2A <= m sin(2 pi/m). Its central angles are
theta_1 <= theta_2 = ... = theta_m, and theta_1 in (0, 2 pi/m] solves
sin theta_1 + (m-1) sin((2 pi - theta_1)/(m-1)) = 2A. Its perimeter is
2 sin(theta_1/2) + 2(m-1) sin((2 pi - theta_1)/(2(m-1))).

Along family m (t = theta_1 from 0 to 2 pi/m, theta_2 = (2 pi - t)/(m-1) >= t), we have
da/dt = (cos t - cos theta_2)/2 >= 0 and dP/dt = cos(t/2) - cos(theta_2/2) >= 0. Both hold because
t <= theta_2 <= pi. The family's end, the regular m-gon, is the next family's start. So Pmax is
continuous and nondecreasing, with Pmax(0+) = 4 and Pmax(a) = 4 + a - a^2/8 + O(a^3).

`lower_bound.py` integrates cell by cell in t. Each cell contributes at least
(lower bound of its a-length) x (lower bound of P^(-2/3) at its right end). The cells cover the
areas up to the regular 400-gon, and the remaining sliver uses Pmax <= 2 pi. All values are
mpmath intervals at 30 digits, accumulated as exact rationals and rounded down. A matching upper
sum shows how close the lower sum is to the exact integral.

## Where the slack is

Equality would need three things at once. Each level line would have to be a maximal-perimeter
polygon (thin triangles at small area). |grad u| would have to be constant along each level line.
And s would have to grow linearly in t. A concave function cannot have all three. We also tried the constraint
from concavity that K_t contains (1-t)D + t x0, so A(t) >= pi (1-t)^2. A hand check of the extremal
path (A from pi at t = 0 to about 2.6 (1-t) near t = 1) suggests that it never binds, so it gives
nothing here. The remaining gap, from about 1.14 to 2.1398, is a measure of
these incompatibilities. Closing it needs an argument that couples neighbouring level sets.

## Pre-registered gates and predictions (arm 9; `lower_bound.py --out-dir results9`)

* **L0 (tests).** `test_lower_bound.py` passes in full, nothing skipped. It checks the closed form,
  the radial case (27 pi/32), the chaining and monotonicity of Bogosel's families, Pmax between the
  centred band and Q, the small-area expansion, and 3,000 random convex polygons in the disk against
  both Pmax and Q. It also checks that the rigorous lower and upper sums bracket a float sum.
* **L1 (claimable bound).** L0 passes, the run prints `consistency=ok`, and no random polygon
  beats Pmax or Q by more than 1e-9. Then we claim min J_inf >= `bogosel.bound_lo`, rounded down to
  4 decimals: "proved, assuming Bogosel's Theorem 6, with interval arithmetic; no human check yet".
  We also claim min J_inf >= 0.9244 (Corollary 1, no outside theorem). If L1 fails, nothing is
  claimed and the failure is reported.
* **Predictions (exploratory).** P9a: the elementary bound is 0.92449 to 5 digits. P9b:
  1.10 <= bogosel.bound_lo <= 1.16 (hand estimate 1.140). P9c: bound_hi - bound_lo < 1e-3.

Together with the record body, this brackets the infinite-height minimum between about 1.14 and
2.1398035. This is the first two-sided bracket we know of. The bracket is wide. It is a start,
not an answer.
