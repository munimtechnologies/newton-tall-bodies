# Note, arm 17s: an exact "hull part + acceleration" splitting of the infinite-height drag, and two dead ends

MV2 of Munim, Inc., 2026-12-08. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name.
Desk proofs and hand checks; **no human expert has checked them**. The numerical check is pre-registered in
PREREG-ARM17S.md (`split_identity.py`, `test_split_identity.py`), which was written before the code ever ran.
Nothing here changes the proved floor 1.459.

## Setting (as in NOTE-ARM11-POINTWISE.md and NOTE-ARM17-RIDGE.md)

u concave on the unit disk D, 0 <= u <= 1, S_t = {u >= t}, h(theta, t) the support function of S_t about the
centre of D (so h(theta, 0) = 1), v = -h_t >= 0 (nondecreasing in t: Lemma 1 of NOTE-ARM11-POINTWISE.md),
rho = h + h_thth, J = int_0^1 int v^3 rho dtheta dt. Write x(theta, t) = h e_theta + h_theta e_theta^perp for the
boundary point of S_t with outward normal theta, so |x|^2 = h^2 + h_theta^2 and |x| <= 1. Below, everything is
proved for bodies with smooth level sets (h smooth in theta and t). Polygonal and kinked bodies follow by
approximation if J is continuous along the approximating family; that step is not checked here, but the closed
forms for hulls over segments (S3) are checked directly.

## S1. Two per-level identities (new as far as we know; elementary)

Integrating v^3 h_thth by parts in theta (periodic) and using v_theta = -h_ttheta:

    (A)  int v^3 rho dtheta = int h v^3 dtheta + (3/2) int v^2 d/dt (h_theta^2) dtheta,
    (B)  int v^3 rho dtheta = 4 int h v^3 dtheta + (3/2) int v^2 d/dt |x|^2 dtheta,

(B) from (A) by d/dt(h_theta^2) = d/dt|x|^2 + 2 h v. With phi = h^(4/3) (when h >= 0) the first term of (A) is
(27/64) int (-phi_t)^3, which is convex in phi; this was idea 5b of the 12-07 playbook.

## S2. The splitting (C): hull part plus a nonnegative acceleration term

Integrate the second term of (B) by parts in t. At t = 0, |x| = 1 (S_0 = D), so

    (C)  J = 4 intint h v^3 dtheta dt  -  (3/2) int v(theta,1)^2 (1 - |x(theta,1)|^2) dtheta
             + 3 intint (1 - |x|^2) v v_t dtheta dt.

The last term is >= 0 for every body (v >= 0, v_t >= 0, |x| <= 1), and it is 0 exactly when each direction's speed
is constant in t wherever the boundary point is strictly inside D. For a hull body
B_T = conv(D x {0}, T x {1}) the speed v = 1 - h_T is constant in t, so the acceleration term vanishes and
J(B_T) = int [4 V^3 - 2 V^4 - (3/2) V^2 (1 - |y_T(theta)|^2)] dtheta, V = 1 - h_T, y_T(theta) the point of T with
normal theta. This formula involves only h_T and |y_T|, not the curvature of T.

**Corollary.** For every admissible body, J >= 4 intint h v^3 - (3/2) int v(.,1)^2 (1 - |x(.,1)|^2), with
equality on all hull bodies. What a body pays above this hull-type expression is the cost of *accelerating* in
directions whose boundary point is not on the rim.

Hand checks (all exact):

| body | 4 intint h v^3 | top term | acceleration | J |
|---|---|---|---|---|
| centred cone | 4 pi | -3 pi | 0 | pi |
| cone with apex at (a, 0) | 4 pi - (3/2) pi a^4 | -3 pi (1 - a^2)(1 + a^2/2) | 0 | pi (1 + 1.5 a^2) |
| hull over centred segment, half-length l | 4 pi - 16 l + (32/3) l^3 - (3/2) pi l^4 | -(3/2)(1 - l^2)(2 pi - 8 l + pi l^2) | 0 | pi - 4 l + 1.5 pi l^2 - (4/3) l^3 |
| ridge B_1 (l = 1) | 5 pi/2 - 16/3 | 0 | 0 | 5 pi/2 - 16/3 = 2.5207 |
| S_t = (1 - t^2) D | 16 pi / 3 | -12 pi | 8 pi | 4 pi / 3 |

The segment row reproduces NOTE-ARM10-CEILING.md section 3 by a different route (an independent check of that
formula). On the full ridge the whole cost sits in the hull part: its tips stay on the rim, so the top term is 0.

## S3. Dead end 1: per-direction relaxations of (A), (B) or (C) are unbounded below

Idea 5b hoped to bound the first term by Jensen in t direction by direction and the second term separately.
Two facts close it as stated:

1. **The convex part is small on the bodies that matter.** On the ridge the first term of (A) is
   5 pi / 8 - 4/3 = 0.6302 of J = 2.5207 (25 %), and its Jensen bound
   (27/64) int (1 - |cos theta|^(4/3))^3 dtheta is about 0.58 (by hand; computed in arm 17s). The rest sits in
   the h_theta term, which has no sign.
2. **Fixed-direction relaxations are vacuous.** Keep one direction, treat |x(theta, t)|^2 as free in
   [h^2, 1] (that is, forget that h_theta is the theta-derivative of h), and take speed a on [0, t0] and b on
   [t0, 1], h(t0) = H, with |x| = 1 at t0 falling to |x| = 0 at the top. The cost of (B) along that direction is
   2 a^2 (1 - H^2) + b^2 (2 H^2 - 3/2), which tends to minus infinity as b grows (t0 -> 1) whenever H^2 < 3/4.
   A real body cannot do this in every direction at once, so any usable bound must keep the coupling
   x = h e_theta + h_theta e_theta^perp across directions.

## S4. Dead end 2 (expected, not proved): a K-direction programme sees only Hoelder

Idea 5a tracks h and v at K fixed directions and uses v >= (1 - h_Pi)/t in between (h_Pi is the support function of
the circumscribed K-gon Pi). The adversary cuts the corners of Pi: the new sides have normals between the sampled
ones, where h_Pi is large, so the bound (1 - h_Pi)/t is small or negative and they cost nothing beyond Hoelder. For
small K, which is all a dynamic programme over 2K continuous states can afford, we expect the charge to fall back to
Hoelder with perimeter at most per(Pi), which the ridge ceiling (NOTE-ARM17-RIDGE.md) caps at about 1.483. Not
proved; recorded so the idea is not re-opened without a new ingredient.

## What this changes

* The open step is unchanged: a floor past ~1.48 must charge, *across* directions, a cost that Hoelder misses.
  (C) says which one: on hulls it is the uneven hull part 4 intint h v^3 - (3/2) int v_1^2 (1 - |x_1|^2); on other
  bodies, add the acceleration term. A programme that bounds the hull part from below over all top sets T, and
  charges acceleration separately, is the next thing to try. It is not yet designed.
* The hull-body formula of S2 gives J(B_T) for any convex top set T from h_T and |y_T| alone. That makes it cheap to
  search hull bodies over general (non-segment) tops; the best hull found so far is the segment screwdriver 2.1452
  (arXiv:2009.12128), above the record 2.13980.

## What is new and what is not

Searches on 2026-12-08 (Google Scholar/arXiv/GitHub for Newton least resistance infinite height with lower bound,
hull of disk and segment, support-function identities) found no lower-bound method for this problem other than
MV2's, and no published form of (A)-(C). The closest work is the limiting problem itself (Lokutsievskiy, Wachsmuth
and Zelikin, Calc. Var. 2022, https://link.springer.com/article/10.1007/s00526-021-02118-y), Plakhov's hull
arguments (arXiv:1908.01042, arXiv:2009.12128) and the convex-hull numerics of arXiv:2511.09177. The identities are
one integration by parts each and may well be folklore; what we add is their reading as "hull part + nonnegative
acceleration term", the exact hull formula in terms of h_T and |y_T|, and the two dead ends.
