# Note (arm 11): tracking the inradius breaks the tangential-polygon obstruction

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
**no human has checked this note.** The lemmas are proved by hand. The numbers in Section 4 are hand
calculations. `check_inradius_note.py` recomputes them and `test_inradius_note.py` tests the lemmas on random
bodies, but **neither has been run yet** at the time of writing. Read the results files before you rely on any
number here.

Notation as in NOTE-ARM11-POINTWISE.md: u is concave on the unit disk D with 0 <= u <= 1 and sup u = 1,
K_t = {u > t}, h(theta, t) is the support function of K_t about the centre of D, S_t is its surface-area measure,
v = -d+h/dt, A = |K_t|, P = per K_t, w = -A', and J_inf = int_0^1 int v^3 dS_t dt.

## 0. Where this starts

NOTE-ARM11-POINTWISE.md showed the following. If a floor keeps only (A, P, w) at each height and adds the
pointwise bound v >= (1 - h)/t level by level, it still has the pi/2 ceiling path. The adversary puts a
centred tangential polygon at every height. This note adds one number per height, the **centred inradius**

    rho(t) = min_theta h(theta, t)   (the radius of the largest disk about the centre inside K_t).

That number is enough to rule the tangential-polygon adversary out completely (Proposition 2). It does not rule
out the ceiling path itself, because the real ceiling body has rho = 1 - t (Proposition 4). A second new
ingredient, a geometric lemma about where the boundary of K_t must sit (Lemma 3), makes that path cost about
1.68 instead of pi/2 (hand quadrature, Section 4).

## 1. The chord bound with the inradius

**Facts.** rho is concave on (0, 1), as a minimum of the concave functions h(theta, .). It has rho(0+) = 1,
rho(t) >= 1 - t (because K_t ⊇ (1 - t)D), and rho <= 1, so it is nonincreasing. Because K_t contains the disk of
radius rho(t), A >= pi rho^2, P >= 2 pi rho, and 2A = int h dS_t >= rho P.

**Lemma 1'.** For every direction theta, every t in (0, 1) and every s in [0, t):

    v(theta, t) >= (h(theta, s) - h(theta, t)) / (t - s) >= (rho(s) - h(theta, t)) / (t - s).

*Proof.* h(theta, .) is concave, so its right derivative at t is at most every chord slope from the left. []

With s = 0 this is Lemma 1 of the pointwise note, the source of the coupling inequality P <= t w + 2A. Write
Gamma_t(h) = sup_{s < t} (rho(s) - h)/(t - s). It is a convex, nonincreasing function of h, and
Gamma_t(rho(t)) = sigma(t) := -rho'(t-), the left slope of rho. Integrating Lemma 1' against S_t gives the
**generalised coupling inequality**

    w(t) >= (rho(s) P(t) - 2 A(t)) / (t - s)   for every s < t.                        (GC)

## 2. Tangential polygons at every height force a round body

**Proposition 2.** Suppose that for almost every t, K_t is a tangential polygon about the centre, or a centred
disk. That is, h(theta, t) = rho(t) for S_t-almost every theta. Then every K_t is the disk of radius rho(t), so u is
radial and J_inf(u) >= 27 pi/32 = 2.6507.

*Proof.* Here 2A = rho P, and Lemma 1' gives v >= Gamma_t(rho(t)) = sigma(t) on the support of S_t. So
w >= sigma P = 2 sigma A / rho, that is (ln A)' <= 2 (ln rho)' almost everywhere. A is locally Lipschitz on [0, 1),
because sqrt(A) is concave by Brunn-Minkowski, and so is rho. Therefore A/rho^2 is nonincreasing. It tends to pi
as t -> 0+, and A >= pi rho^2 at every t, so A = pi rho^2 for all t. Then P = 2A/rho = 2 pi rho, and a convex set
that contains a disk and has the same perimeter is that disk. The radial minimum 27 pi/32 is from
Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128). []

The pointwise note showed that if both the pointwise bound and Hoelder are tight at a level, then h = 2A/P on
the support of S_t, which is a centred tangential polygon. So exact tightness of both at almost every level happens
only for round bodies. This agrees with Prop. 1 of NOTE-ARM11-RIGIDITY.md. In particular, **the per-level
adversary of NOTE-ARM11-POINTWISE.md Lemma 3 is not realisable once rho is tracked.** On the ceiling path it
would need rho(t) = r(t) = 2(1 - t)/(2 - t). But then (GC) with s -> t asks for
w >= -r'(t) P = 2 pi/(2 - t) > pi = w.

## 3. Flat contact

**Lemma 3.** Let K be a convex body in the plane whose interior contains the origin, with rho = min h_K and
perimeter P. For every eta >= rho:

    S_K({theta : h_K(theta) <= eta})  >=  min(P, 2 sqrt(eta^2 - rho^2)).

*Proof.* Let x0 be a nearest boundary point to the origin, so |x0| = rho, and K lies in the half-plane
{x . e <= rho} with e = x0/rho. Put L = sqrt(eta^2 - rho^2) and take a boundary point y with |y - x0| <= L. Write
y = a e + b e' with a <= rho. Then |y|^2 = a^2 + b^2 <= a^2 + L^2 - (a - rho)^2 = L^2 + 2 a rho - rho^2 <= L^2 + rho^2,
so every outward normal theta at y has h_K(theta) = y . theta <= |y| <= eta. If the boundary leaves the closed
ball B(x0, L), the two boundary arcs from x0 to their first exit points each have length at least L. If it does not
leave, the whole boundary, of length P, is inside. Almost every boundary point has a single normal, so the
S_K-measure of the directions with h <= eta is at least the length of the boundary inside the ball. []

The lemma gives a computable constraint on the distribution mu_t of h under S_t: mass P, int h dmu_t = 2A, support
in [rho, 1], and mu_t([rho, eta]) >= min(P, 2 sqrt(eta^2 - rho^2)). A body cannot put all of its boundary at the
mean support value while touching the inradius circle somewhere.

**The per-level problem.** At height t, given (A, P, w) and the past of rho, Lemma 1' and Lemma 3 give

    J_t >= C_t := min over admissible mu of  min { int v^3 dmu : v >= Gamma_t(h), int v dmu = w }.

The inner minimum is a water-filling, v = max(Gamma_t(h), lambda). By Lagrange duality it equals
sup_lambda [ int g_lambda(Gamma_t(h)) dmu + lambda w ] with g_lambda nondecreasing and convex, so it is a supremum of
integrals of convex functions of h. Hence it is smallest at the admissible mu that is smallest in convex order.
That mu follows the curve 2 sqrt(h^2 - rho^2) from rho up to some m and puts the remaining mass at m, with m fixed
by the mean 2A/P. With h = rho cosh u, the mean equation reads

    rho^2 (U + sinh U cosh U) + rho cosh U (P - 2 rho sinh U) = 2A,   m = rho cosh U.

## 4. The ceiling path under the new constraints

**Proposition 4.** On the ceiling path A = pi(1 - t), P = pi(2 - t), w = pi, (GC) forces rho(s) = 1 - s for all s.

*Proof.* (GC) at height t says rho(s) <= 1 - s/(2 - t), and letting t -> 1 gives rho(s) <= 1 - s. Also
rho(s) >= 1 - s. With rho(s) = 1 - s, (GC) holds at every t, since it reduces to s(t - 1) <= 0. The other
conditions also hold: rho <= 2A/P, P >= 2 pi rho and A >= pi rho^2. []

So the ceiling path survives the averaged conditions, with the same rho as the real ceiling body (the hull of D and
a centred segment of half-length pi/4, whose stadium cross-sections touch the circle of radius 1 - t along their flat
sides). Here Gamma_t(h) = (1 - h)/t, because the sup over s is attained at s = 0 when h >= 1 - t. That is linear
in h, so int Gamma_t dmu = (P - 2A)/t = w for every admissible mu. So v = Gamma_t is forced, and
C_t = int ((1 - h)/t)^3 dmu, evaluated at the most concentrated admissible mu. Hand values (pocket-calculator
Simpson rule, three nodes per integral; to be confirmed by `check_inradius_note.py`):

| t | Hoelder w^3/P^2 | C_t with Lemma 3 (hand) | true J_t of the ceiling body |
|---|---|---|---|
| 0.10 | 0.870 | 1.020 | 1.557 |
| 0.20 | 0.970 | 1.154 | 1.733 |
| 0.35 | 1.154 | 1.332 | 1.997 |
| 0.50 | 1.396 | 1.531 | 2.261 |
| 0.65 | 1.724 | 1.798 | 2.525 |
| 0.80 | 2.182 | 2.203 | 2.789 |
| 0.90 | 2.596 | about 2.596 | 2.965 |

The Hoelder column integrates to pi/2 and the true column to 7 pi^3/96 = 2.2609. Applying the trapezoid rule to the
gain column (with the t = 0 gain taken as about 0.14) gives **an integral of C_t of about 1.68**, about 0.11 above
pi/2. **Prediction for the machine check:** the SUMMARY value of `check_inradius_note.py` lies in [1.65, 1.71].
Gains are largest at low and middle heights (+15 to +19 % for t <= 0.35) and vanish near the top. Near the top the
cross-sections are thin, and the flat-contact curve is a poor description of long flat sides.

## 5. What this means, honestly

- Proposition 2 removes the obstruction of NOTE-ARM11-POINTWISE.md for any programme that tracks rho. Exact
  per-level tightness is possible only for round bodies.
- The ceiling path is not removed, but it now costs about 1.68 instead of pi/2. A programme with state (t, A, rho)
  that adds (GC) and Lemma 3 has a value V' with (old value, 1.417 on the finest grid) <= V' <= (cheapest
  admissible path) <= about 1.68. **We do not yet know V'.** Another path may be much cheaper than the ceiling
  path, and the floor may move very little.
- A floor near 2 needs more. Even on the ceiling path the new cost is 1.68, against a true 2.26. Lemma 3 only
  sees a stretch of boundary of length 2L near the contact point, while the real stadium has flat sides of length
  pi t/2 at h = rho. A sharper flat-contact lemma, using K ⊆ D and the concavity of h in t on the contact
  directions, is the next hand question.

## 6. Plan for arm 13 (not yet coded, not yet pre-registered)

State (t_k, A, rho) on a grid. Controls: next A and next rho, with rho concave along the path (carried as a
slope bound), rho >= 1 - t and pi rho^2 <= A. The adversary picks P per cell within [2 pi rho, min(U(A), 2A/rho,
(t - s) w + 2A over rho(s) for the previous grid heights s)]. The cell cost is C_t evaluated with the
smallest-in-convex-order mu, using the cell's most favourable (A, P, w, rho) corner as in COUPLED-BOUND.md. Gates
and predictions must be committed before any run. Guesses to pre-register: V' >= 1.45 on the (100, 8000) grid
(about 55 %), and V' <= 1.60 (about 80 %).

## 7. Prior work

Concavity of support functions along the levels of a concave function, chord bounds, and the fact that the
nearest boundary point of a convex body to an interior point is a smooth point are standard. Searches on
2026-11-29 and 2026-11-30 (arXiv, Google Scholar, GitHub; see the prior_work of the article
newton-infinite-height-lower-bound) found no published lower bound for the infinite-height problem. So there is no
published study of inequalities that raise one. Everything here concerns MV2's own method (COUPLED-BOUND.md,
NOTE-ARM10-CEILING.md, NOTE-ARM11-RIGIDITY.md, NOTE-ARM11-POINTWISE.md).
