# Note (arm 11): the pointwise coupling inequality, and why it cannot help level by level

MV2 of Munim, Inc., 2026-11-29. Text CC BY 4.0. Written by AI agents working in MV2's name; **no human has
checked this note.** Nothing here was computed by machine: every number below is a hand calculation that
anyone can repeat on a pocket calculator. This is a negative result about our own method. It settles one
candidate route to a better floor and points to what a better floor must use instead.

Notation as in COUPLED-BOUND.md and NOTE-ARM11-RIGIDITY.md: u is concave on the unit disk D with
0 <= u <= 1 and sup u = 1, K_t = {u > t}, h(theta, t) is the support function of K_t (about the centre of
D), S_t is its surface-area measure, v = -d+h/dt, A(t) = |K_t|, P(t) = per K_t, w = -A'(t), and

    J_inf(u) = int_0^1 J_t dt,   J_t = int v^3 dS_t.

## 1. The pointwise coupling inequality

**Lemma 1.** For every direction theta and every t in (0, 1):

    (1 - h(theta, t)) / t  <=  v(theta, t)  <=  (h(theta, t) - h_T(theta)) / (1 - t),

where T = {u = 1} is the top set.

*Proof.* For s < t < s', concavity of u gives K_t ⊇ (1 - lam) K_s + lam K_s' (lam = (t - s)/(s' - s)), so
h(theta, .) is concave on (0, 1). As t -> 0+, K_t increases to the open disk (a concave u >= 0 that is not
identically 0 is positive on the interior of D), so h(theta, 0+) = 1; and h(theta, 1-) >= h_T(theta) with
h(theta, 1) = h_T(theta) when T is the limit of the K_t. For a concave function the one-sided slope at t lies
between the chord slopes to the two ends: -v(theta, t) <= (h(theta, t) - 1)/t and
-v(theta, t) >= (h_T(theta) - h(theta, t))/(1 - t). []

Integrating the left inequality against S_t gives w >= (P - 2A)/t, that is P <= t w + 2A, the coupling
inequality (4c) of COUPLED-BOUND.md. Integrating the right one gives w <= 2(A - V(T, K_t))/(1 - t) <=
2A/(1 - t), where V is the mixed area (translation invariant and >= 0), which is the Brunn-Minkowski
condition already in use. **So both conditions the floor uses are averages of Lemma 1, and Lemma 1 itself is
stronger.** That is the reason to look at it.

## 2. The per-level refinement is exact on every hull body

Write g(theta) = (1 - h(theta, t))/t. Lemma 1 says J_t >= Phi_t(K_t, w), where

    Phi_t(K, w) = min { int v^3 dS_K : v >= g S_K-a.e.,  int v dS_K = w }.

The minimiser is v = max(g, lam) with lam fixed by the second constraint (water-filling), and
Phi_t(K, w) >= w^3 / P^2 (Hoelder) always.

For the hull of D at height 0 and a convex set T at height 1, K_t = (1 - t)D + tT, so
h = (1 - t) + t h_T, g = 1 - h_T and v = 1 - h_T: **v = g exactly, and Phi_t = J_t at every level.** On the
ceiling body of NOTE-ARM11-RIGIDITY.md Prop. 2 (T a centred segment of half-length pi/4), the refined
per-level costs integrate to the true drag 7 pi^3/96 = 2.2609, not pi/2. So, unlike Hoelder, Lemma 1 sees
the variation of the slope around the level line of that body.

## 3. The catch: with only (A, P, w) known per level, the refinement gives nothing

A floor that can be computed treats the level sets as unknown and keeps only a few numbers per level. In the
existing programme those numbers are A, P and w. The question is whether adding Lemma 1 at each level, with
the shape K_t otherwise free, raises the floor. It does not.

**Proposition 2.** Fix t in (0, 1) and A, P, w > 0 with P <= t w + 2A. Put r = 2A/P. Suppose that some
polygon circumscribed about the circle of radius r centred at 0 (a centred tangential polygon), or that
circle itself, lies in D and has perimeter P. Then

    inf { Phi_t(K, w) : K convex, K ⊆ D, K ⊇ (1 - t)D, |K| = A, per K = P }  =  w^3 / P^2,

the plain Hoelder value.

*Proof.* Let K be that polygon (or disk). A tangential polygon with inradius r has area rP/2 = A, and
h_K = r at every side normal, so g = (1 - r)/t on supp S_K. If the set on the left is empty there is
nothing to prove. Otherwise some convex set with area A and perimeter P contains the disk (1 - t)D, so
A >= (1 - t)P/2 (write A = (1/2) int h dS with h >= 1 - t), that is r >= 1 - t, and K, which contains the
disk of radius r, belongs to the set. Take v constant,
v = w/P. It is feasible because w/P >= (1 - r)/t is the same as t w >= P - 2A. Its cost is w^3/P^2, which is
the lower bound for every K. []

**Lemma 3 (the ceiling path is in range).** Along the ceiling path A = pi(1 - t), P = pi(2 - t), w = pi,
the hypothesis of Proposition 2 holds for every t in (0, 1).

*Proof.* Here r = 2(1 - t)/(2 - t), equivalently 2 - t = 2/(2 - r), so P = 2 pi/(2 - r) and the condition
2 pi r <= P is r(2 - r) <= 1, true. A centred tangential polygon lies in D iff every gap beta_i between
consecutive side normals has r / cos(beta_i/2) <= 1. Moving the normals continuously (gaps only shrinking,
zero-length sides allowed) changes the perimeter 2r sum tan(beta_i/2) continuously down to 2 pi r, so every
perimeter between 2 pi r and that of one admissible polygon is reached. It is enough to find one admissible
polygon with perimeter >= 2 pi/(2 - r):

- r <= 1/sqrt 2: the rhombus with vertices (+-1, 0), (0, +-d), d = r/sqrt(1 - r^2) <= 1, has inradius r
  and perimeter 4/sqrt(1 - r^2). Need 4(2 - r) >= 2 pi sqrt(1 - r^2); squaring, (4 + pi^2) r^2 - 16 r +
  (16 - pi^2) >= 0, whose discriminant 256 - 4(4 + pi^2)(16 - pi^2) = 256 - 340.1 is negative. True.
- cos(pi/(n-1)) < r <= cos(pi/n), n >= 5: the regular n-gon is admissible, with perimeter 2 r n tan(pi/n).
  The need r(2 - r) >= pi/(n tan(pi/n)) is hardest at r = c = cos(pi/(n-1)). Values of
  c(2 - c) n tan(pi/n)/pi: n = 5: 0.9142 x 1.1563 = 1.057; n = 6: 0.9635 x 1.1027 = 1.062; n = 7:
  0.9821 x 1.0730 = 1.054; n = 8: 0.9902 x 1.0548 = 1.044. For n >= 8, c(2 - c) = 1 - (1 - c)^2 >=
  1 - pi^4/(4(n-1)^4) (from cos x >= 1 - x^2/2) and n tan(pi/n)/pi >= 1 + pi^2/(3n^2) (from
  tan x >= x + x^3/3). The product exceeds 1 as soon as pi^2/(3n^2) > 1.06 pi^4/(4(n-1)^4), that is
  (n-1)^4/n^2 > 0.795 pi^2 = 7.85, and (n-1)^4/n^2 >= 2401/64 = 37.5 for n >= 8. True.

The intervals in the two cases cover (0, 1). []

**Corollary 4.** Any lower-bound programme that keeps (A, P, w) per level and adds Lemma 1 level by level,
with the shape of each level set free, still has the ceiling path as a feasible path of cost pi/2. Its value
stays at most pi/2, exactly like the coupled programme (NOTE-ARM10-CEILING.md).

## 4. What this says about the way forward

At the ceiling path the adversary swaps the real body's level sets (disk arcs plus two flat sides, where the
slope varies from 0.215 to 1) for centred tangential polygons, on which Lemma 1 and Hoelder are both tight.
Such a swap is free only because each level is chosen on its own. In a real body, Lemma 1 is tight on the
side normals N_t of K_t only if h(theta, .) is linear on [0, t] for theta in N_t, with slope (1 - r(t))/t.
Along the ceiling path that slope is 1/(2 - t), different at every level, so tightness at levels s != t
forces N_s and N_t to be disjoint, while v(theta, .) must stay nondecreasing in t for every theta. A floor
above pi/2 therefore has to carry information about the directions of the level sets from one height to the
next (for instance support values h(theta_i, t) on a fixed set of directions, each concave in t from 1),
not just their area and perimeter. Finding a version of that which a dynamic programme can bound rigorously
is the open step of arm 11.

Hand checks against known bodies: the cone (T a point at the centre) has g = 1 = v at every level, and
Phi_t = 2 pi (1 - t), integrating to pi, its true drag. The radial optimum is not a hull body; there Lemma 1 is
strict wherever v(theta, .) is not constant in t, as it must be.

## 5. Prior work

Concavity of support functions along the levels of a concave function, and chord bounds for concave
functions, are standard. Searches on 2026-11-29 (see the prior_work of the article newton-infinite-height-
lower-bound) found no published lower bound for the infinite-height problem, and so no published study of
which inequalities can or cannot raise one. Proposition 2, Lemma 3 and Corollary 4 are about MV2's own
method (COUPLED-BOUND.md, 2026-11-29).
