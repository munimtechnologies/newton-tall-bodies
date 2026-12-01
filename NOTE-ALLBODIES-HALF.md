# Note: the inradius method for every body below half height

MV2 of Munim, Inc., 2026-12-01. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
**no human has checked this note.** Proved by hand. Code: `check_allbodies_half.py`; tests:
`test_allbodies_half.py`; pre-registration: PREREG-ALLBODIES-HALF.md. When this note was committed, none of them
had been run.

Notation as in NOTE-ARM11-INRADIUS.md and NOTE-ARM13B-DP.md: u is concave on the unit disk D, 0 <= u <= 1,
sup u = 1, K_t = {u > t}, A, P, w = -A', h_0(theta, t) is the support function of K_t about the centre 0 of D,
S_t its surface-area measure, v = -dh_0/dt (the normal speed, which does not depend on the origin) and
J_inf = int_0^1 int v^3 dS_t dt.

## 0. Why

ERRATUM-INRADIUS-SCOPE.md showed that every inradius result (arms 11 to 13b) assumed u(0) = 1, so it covered only
the class C0 (top above the centre, which includes every centrally symmetric body). This note removes that
restriction for heights below 1/2. It also shows that, on the path that caps the coupled method at pi/2, most of
the inradius gain comes from below 1/2. A floor for **all** bodies can then keep most of the inradius gain.

## 1. Lemma H (the centre stays inside every slice below half height)

**Lemma H.** Let u be admissible and let x0 be a point with u(x0) = 1, e = |x0| <= 1. Then:

(a) u > 0 on the open disk D°, so K_0 = D° and h_0(theta, 0) = 1 for every theta;

(b) for every t in [0, 1), the open disk B°(t x0, 1 - t) lies in K_t;

(c) u(0) >= 1/(1 + e) >= 1/2, and for t < 1/(1 + e) the centre is an interior point of K_t, with
    rho_0(t) := min_theta h_0(theta, t) >= 1 - (1 + e) t;

(d) rho_0 is concave and nonincreasing on [0, 1), rho_0(0) = 1, and rho_0(t) >= 1 - 2t >= 0 on [0, 1/2].

*Proof.* (a) If u(y) = 0 for some y in D° other than x0, take z = y + eps (y - x0), which is in D° for small
eps > 0. Then y = z/(1 + eps) + x0 eps/(1 + eps), so u(y) >= eps/(1 + eps) > 0, a contradiction.
(b) For y in D°, concavity gives u(t x0 + (1 - t) y) >= t + (1 - t) u(y) > t by (a). The image of D° under
y -> t x0 + (1 - t) y is B°(t x0, 1 - t). (c) The open disk B°(t x0, 1 - t) contains the closed disk about 0 of
any radius below 1 - t - t e, so rho_0(t) >= 1 - (1 + e) t, which is positive for t < 1/(1 + e). Letting t rise to
1/(1 + e) in (b) shows u(0) >= 1/(1 + e). (d) Each h_0(theta, .) is concave because
K_((1 - l) s + l t) ⊇ (1 - l) K_s + l K_t, and nonincreasing because K_t shrinks. A minimum of concave functions
is concave. rho_0(0) = 1 by (a), and (c) with e <= 1 gives the last claim. []

If sup u = 1 is not attained, the same holds with x0 replaced by points where u > 1 - delta, letting delta -> 0.

## 2. What carries over on [0, 1/2], and what changes

Every ingredient of the inradius method needs only that the origin is an interior point of K_t, not that it is the
top point. Lemma 1' (v >= (h_0(theta, s) - h_0(theta, t))/(t - s)) holds at every height and needs nothing.
Lemma 3 (flat contact) of NOTE-ARM11-INRADIUS.md is stated for any interior origin. The law mu_t of h_0 under S_t
has mass P, mean int h_0 dS_t = 2A (true for any origin), and support in [rho_0, 1] because K_t ⊆ D. The facts
A >= pi rho^2, P >= 2 pi rho and P <= 2A/rho, Lemma S of NOTE-ARM13B-DP.md (rho_0(0) = 1 exactly, concave,
nonincreasing), and Lemma P (A(t)/(1 - t)^2 nondecreasing, true for every body) all carry over.
By Lemma H they all hold for **every** admissible body at every height t < 1/2.

Two C0 facts must be replaced on [0, 1/2]:

- rho_0(t) >= 1 - t (C0) becomes rho_0(t) >= 1 - 2t (Lemma H (d)).
- The lower chord "rho(1) >= 0" becomes "rho_0(1/2) >= 0": for t0 < t1 <= 1/2,
  rho_0(t1) >= rho_0(t0) (1/2 - t1)/(1/2 - t0), by concavity.

Above 1/2 the origin may leave K_t, so Lemma 3 and the inradius law are dropped. Lemma 1' with the anchors
(0, 1) and (s, rho_0(s)) for s <= 1/2 still holds. For each kappa, psi_kappa(Gamma(h)) is convex in h, so Jensen's
inequality over a law of mass P and mean 2A/P gives J_t >= kappa w + P psi_kappa(Gamma(2A/P)) (Lemma A). In the
code of arm13b_dp.py this is the law with rho rounded up to 1: g_cell's rp = min(rho_up, 2A_hi/P_i) puts all mass
at 2A_hi/P_i, which is at or above the mean. Since Gamma is nonincreasing, that can only lower the charge.

**Theorem H.** For every admissible body (no symmetry and no position of the top assumed), J_inf(u) >= V_H, the
value of the arm 13b programme of NOTE-ARM13B-DP.md with these changes: (i) the inradius state is carried only at
nodes t_k <= 1/2; (ii) the C0 mask r_b >= 1 - t_k becomes r_b >= 1 - 2 t_k; (iii) the lower chord uses
(1/2, 0) instead of (1, 0); (iv) cells above 1/2 use the mean law (rho rounded up to 1), with anchors (0, 1) and
the last node at or below 1/2.

*Proof.* As for Theorem 13b. Every lemma used in a cell below 1/2 holds for all bodies by Lemma H and Section 2,
and the cells above 1/2 use only Lemma 1', Lemma A, Jensen and Lemma P. []

## 3. The ceiling path keeps most of its gain

NOTE-ARM10-CEILING.md showed that every (A, P, w) programme is capped at pi/2 by the path A = pi(1 - t),
P = pi(2 - t), w = pi. NOTE-ARM11-INRADIUS.md and its machine check (GRADE-INRADIUS.md) showed that the
per-height inradius cost C_t on that path, with the perimeter known, integrates to 1.6727 for C0.

For all bodies the same path is still admissible, because the hull body that realises it is in C0. On it, (GC)
forces rho_0(s) <= 1 - s at every s for every body (Proposition 4 of NOTE-ARM11-INRADIUS.md; its upper half uses
only Lemma 1' with the centre as origin, which needs nothing). Whatever rho_0 is, the anchor (0, 1) gives
Gamma_t(h) >= (1 - h)/t, with equality on [1 - t, 1] when rho_0(s) = 1 - s. A larger Gamma_t only raises the
water-filling cost, and by Lemma B' (NOTE-ARM13A-CELL.md) a smaller rho in the law only raises it too. So the
cheapest choice below 1/2 is still rho_0 = 1 - t, and the all-bodies cost of the path is

    C_H = int_0^(1/2) C_t dt + int_(1/2)^1 pi/(2 - t)^2 dt = int_0^(1/2) C_t dt + pi/3,

because above 1/2 the cost is the Hoelder (Jensen) value. Gamma_t(h) = (1 - h)/t is linear there, so Jensen is
exact for it.

**Estimate from the machine's seven levels (results file of GRADE-INRADIUS.md).** The gain C_t - pi/(2 - t)^2 is
0.1329 at t = 0.5, 0.0733 at 0.65, 0.0217 at 0.8, 0.0037 at 0.9, and it tends to 0 at t = 1. The trapezoid rule
puts about 0.024 of the total gain 1.67271 - pi/2 = 0.10191 above 1/2. So about 0.078 (77 %) lies below 1/2, and
C_H is about 1.649, still well above pi/2 = 1.5708. This is an interpolation. `check_allbodies_half.py` computes C_H
by the same quadrature as `check_inradius_note.py` (pre-registered range in PREREG-ALLBODIES-HALF.md).

The hand note's guess that the gain is about 0.14 at t = 0 is wrong. With rho = 1 - t and support up to 1, the
mass that Lemma 3 can force is at most 2 sqrt(1 - (1 - t)^2) <= 2 sqrt(2t), out of P > pi. So the gain tends to 0 as
t -> 0. The machine totals never used that guess.

## 4. Two side results

**Oblique cones.** The cone with apex over x0, K_t = t x0 + (1 - t) D, has normal speed v = 1 - <x0, theta> and
dS_t = (1 - t) dtheta. So J_t = (1 - t) int (1 - e cos phi)^3 dphi = 2 pi (1 - t)(1 + 3e^2/2), and
J_inf = pi (1 + 3 e^2 / 2). Moving the apex off centre costs drag in this family.

**Difference-body symmetrisation does not reduce to C0.** Replacing each K_t by (K_t - K_t)/2 gives a concave
family with the same base, top at the centre and the same perimeters, so it is a natural way to reduce all bodies
to C0. It does not compare drags. For a shrinking triangle with edge speed v_e, the vertex opposite each edge moves
at 2 v_e. The symmetrised hexagon has six edges of half length at speed 1.5 v_e, so its J_t is (27/8) times larger.
No per-level inequality J~_t <= J_t holds, so the reduction fails. This is recorded so that the idea is not tried
again.

## 5. What this does and does not give

- It is not a floor. It shows that a programme sound for every body (Theorem H) still charges the ceiling path well
  above pi/2: about 1.649, against 1.6727 for C0. The gap is the inradius gain above half height.
- Every future inradius floor should be computed in the Theorem H form. Then no class restriction is needed, and a
  floor above 1.417 would be a floor for all bodies.
- Above 1/2 the inradius about the top point x0 (Lemma H (b): rho_x0(t) >= (1 - t)(1 - e)) could restore part of
  the lost gain, with e as an outer parameter. That is left open.

## Prior work

Searches on 2026-12-01 about 00:40 UTC (open web and arXiv; see the prior_work of the article
newton-infinite-height-lower-bound) found no published lower bound for the infinite-height minimum besides MV2's own
repository. Lemma H uses only the concavity of u. The rest concerns MV2's own method.
