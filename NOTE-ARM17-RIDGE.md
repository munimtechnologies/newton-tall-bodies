# Note, arm 17: the full-diameter ridge and the ceiling of Hoelder-only floors

MV2 of Munim, Inc., 2026-12-07. Text CC BY 4.0. Written by AI agents working in MV2's name. Desk proofs and hand
calculations; **no human expert has checked them**, and the numbers marked "by hand" are computed for the first
time by arm 17a (PREREG-ARM17A.md, `ridge_shape.py`). Nothing here changes the proved floor 1.459.

## What was already in this repository (not new here)

J(u) = int over the unit disk D of dx / |grad u|^2 over concave u with 0 <= u <= 1; S_t = {u >= t}; h(theta, t) the
support function of S_t; v = -dh/dt the normal speed of the level line; J = int_0^1 F_t dt, F_t = int v^3 dS; the
floors charge each level by Hoelder, F_t >= w^3 / P^2 (w = int v dS = -A', P the perimeter).

* h is concave in t, so v is nondecreasing in t in every direction, and v >= g := (1 - x . n) / t on the boundary
  of S_t (NOTE-ARM11-POINTWISE.md, Lemma 1). Its average is the coupling P <= t w + 2A.
* The water-filling charge Phi_t = min { int v^3 dS : v >= g, int v dS = w } satisfies F_t >= Phi_t >= w^3 / P^2 and
  is exact on every hull of D x {0} and a top set at height 1 (same note). A programme that keeps only (A, P, w) per
  level gains nothing from it, because the adversary swaps each level set for a centred tangential polygon
  (same note, Proposition 2); a real gain needs information about directions carried between heights ("the open step
  of arm 11").
* The hull B_l of D x {0} and the top segment [-l, l] x {0} x {1} has stadium level sets with
  w = 2 (pi - 2l)(1 - t) + 4 l t, P = 2 pi (1 - t) + 4 l t, and J(B_l) = pi - 4l + (3 pi / 2) l^2 - (4/3) l^3
  (NOTE-ARM10-CEILING.md, section 3), smallest at l = 0.5553 with value 2.1452 (the screwdriver of
  arXiv:2009.12128). The coupled method cannot pass pi/2 because the path A = pi (1 - t) costs pi/2
  (NOTE-ARM10-CEILING.md), and that path is the body B_{pi/4} (NOTE-ARM11-RIGIDITY.md, Proposition 2).

## R1. The full-diameter ridge is cheaper: about 1.483 (new, by hand)

The earlier notes stopped at l = pi/4. For the full diameter, l = 1,

H(B_1) = int_0^1 w^3 / P^2 dt, w = (2 pi - 4) + (8 - 2 pi) t, P = 2 pi - (2 pi - 4) t.

By hand: integrand 0.3015, 0.6115, 1.1729, 2.1793, 4 at t = 0, 1/4, 1/2, 3/4, 1; Simpson gives 1.484, the
antiderivative 1.483. For comparison H(B_0.9) is about 1.514 and H(B_{pi/4}) = pi/2. The body's true cost is
J(B_1) = 5 pi / 2 - 16/3 = 2.5207.

**Proposition (ridge ceiling).** Let a lower bound for J be an integral over t of a level charge that, on a real
body's own level sets, is at most the Hoelder charge w^3 / P^2. Then what it proves for all bodies is at most
inf over bodies of H(u) <= H(B_1), about 1.483.

Proof: the bound holds for B_1, where it is at most H(B_1). QED.

This covers the coupled programmes and their node-split corrections (arms 9 and 10), whatever perimeter bound or
extra state they use. It does not cover arm 13, whose charge is Phi_t with inradius anchors.

## R2. What it changes

* **The Hoelder-only family is finished.** The published floor is 1.459, the coupled relaxation's own limit is
  about 1.466 to 1.468 (GRADE-COUPLED-FINER-E.md), and no Hoelder-only bound can pass about 1.483. At most 0.024 is
  left, and at most about 0.016 of the relaxation's value is slack (paths no body follows).
* **Arm 14's "path loss" is not slack.** On the record body the chain was J = 2.1398 >= H = 1.7766 >= C = 1.7681
  >= 1.459, and 45 % of the gap sat in the last step (GRADE-ARM14.md). That step compares the record with the
  cheapest path. The cheapest path is, to within 0.024, a real body: the ridge. So sharper path or perimeter
  constraints can recover at most 0.024 of the 0.309; the rest is the difference between two real bodies under a
  functional (Hoelder's) that prefers the wrong one. Of the whole gap 0.681, at least 0.657 (96 %) has to come from
  charges beyond Hoelder.
* **Why Hoelder prefers the ridge.** Its level sets stay long (P falls only from 2 pi to 4) while the round ends
  hardly move (v = 1 - |cos theta|, zero at the tips), so w is small where P is large. The cheapest path of the
  programme has A(1/2) = 1.799; the ridge has A(1/2) = pi/4 + 1 = 1.785; both end as a sliver of perimeter 4 with
  w = 4. The ridge's Hoelder loss J - H is about 1.04, the record body's is 0.363.
* **Arm 16a's exact zero** (GRADE-ARM16A.md): near the top the adversary's set is a sliver along a diameter with
  polar moment about A/3, and Lemma M3 asks only for A P^2 / 192 = A/12. A real body satisfies every true inequality
  between area, perimeter and polar moment, so no such inequality can move a Hoelder-only bound past 1.483.

## R3. The lemma term on the ridge (by hand)

The lemma F_t >= w^3 / P^2 + 2 m V_t (m = w / P, V_t the speed variance; NOTE-GAP-ANATOMY.md) has on the ridge
2 m V = 0.4325, 0.7414, 0.9689, 0.8853, 0 at t = 0, 1/4, 1/2, 3/4, 1, so int 2 m V dt is about 0.74 and
H + lemma is about 2.22, against 2.020 on the record body (1.776648600 + 0.243440718, arm 14). With a variance
charge the ridge stops being the cheapest known body. If the speed variance can be bounded below inside a
programme, the headroom on the bodies we know is up to about 2.0; arm 17a scans two-level ridges for a cheaper one.

## R4. A remark for the directional programme

The open step is still a state that carries directions between heights. One constraint such a programme can use,
besides v >= g: a direction never slows down. Example: S_t = hull of the disk of radius r(t) and the points
(+-1, 0) has h = max(r(t), |cos theta|); where the maximum switches, v drops from -r' to 0, so this family, which
is tangential at every level, is not the level-set family of any concave function. In the variables h(theta, t)
the dynamics are linear, the cost is int v^3 (h + h'') d theta, and both constraints are linear.

## What is new and what is not

New as far as we can tell (searches on 2026-12-07 found no lower-bound method for this problem other than ours):
the ceiling of about 1.483 for Hoelder-only floors through the full-diameter ridge, and the reading of arm 14's
path share that follows. Everything in the first section is from earlier notes in this repository or from
arXiv:2009.12128. This is a statement about our own method: a map of where a better floor cannot and can come
from, not a better floor.
