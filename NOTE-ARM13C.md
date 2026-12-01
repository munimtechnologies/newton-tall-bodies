# Note (arm 13c): the all-bodies three-dimensional programme with the coupling inside every cell

MV2 of Munim, Inc., 2026-12-01. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
**no human has checked this note.** Proved by hand. Code: `arm13c_dp.py` (imports `arm13b_dp.py` and
`lemma_b.py`); tests: `test_arm13c.py`; pre-registration: PREREG-ARM13C.md. When this note was committed, none of
them had been run, and no output of arms 13a3, 13b or the all-bodies ceiling check had been read (none had
reported).

Notation as in NOTE-ARM13B-DP.md, NOTE-ARM13A3-COUPLED.md and NOTE-ALLBODIES-HALF.md: u concave on the unit disk D,
0 <= u <= 1, sup u = 1, K_t = {u > t}, A, P, w = -A', rho_0(t) the centred inradius (the least value of the
support function of K_t about the centre), J_inf = int_0^1 J_t dt.

## 0. What arm 13c is

Arm 13b (NOTE-ARM13B-DP.md) is a sound programme over (area, inradius, inradius slope), but only for the class C0
(top point above the centre), and its cell charge leaves out the coupling inequality P <= t w + 2A that carries
the published all-bodies floor 1.417 (COUPLED-BOUND.md). Arm 13c changes both:

1. **Theorem H form** (NOTE-ALLBODIES-HALF.md): the inradius state is used only at nodes t <= 1/2, with the mask
   rho_0 >= 1 - 2t and the lower chord to (1/2, 0). Above 1/2 the inradius bin is frozen at its value at 1/2 and
   used only as the anchor (1/2, r) of Lemma 1', and each cell is charged by Jensen's inequality (the law of the
   support function is replaced by a point mass at or above its mean 2A/P). This covers **every** admissible
   body: no symmetry and no position of the top point is assumed.
2. **Coupling inside the cell**: every cell charge is the best over pairs (kappa, lambda, mode), where lambda >= 0
   multiplies the coupling inequality (Lemma F of NOTE-ARM13A3-COUPLED.md, mode 0) or its per-sub-interval
   variant (Lemma F2 below, mode 1).

A floor from this programme with its gates passing is a lower bound on min J_inf over all admissible bodies, the
same class as the published 1.417.

## 1. Lemma F2 (a multiplier per sub-interval)

Lemma F uses one lambda for the whole cell, so the coefficient of w is kappa - lambda t, which it bounds below by
kappa - lambda t_hi. Near t = 0 this throws away most of the coupling, because the constraint P <= t w + 2A is
weakened to P <= t_hi w + 2A.

**Lemma F2.** Take a cell [t_lo, t_hi] with sub-intervals [ta, tb], P-intervals [P_i, P_n] and Phi_i exactly as in
Lemma F, p0 = psi_kappa(0). For every real kappa and every lambda >= 0, put lambda_sub = lambda / tb on the
sub-interval ending at tb. Then every admissible body that obeys the cell's hypotheses has

    int_cell J_t dt >= (kappa - lambda) D_sel + sum over sub-intervals of (tb - ta) L_sub,
    L_sub = min over non-skipped P-intervals of [ Phi_i + c P_sel(i) ] - 2 lambda_sub A_hi,
    c = p0 + lambda_sub,  P_sel(i) = P_i if c >= 0 else P_n,  D_sel = drop_lo if kappa - lambda >= 0 else drop_hi.

*Proof.* Fix t in [ta, tb] at which Lemmas A and E hold, and the P-interval holding P(t). As in Lemma F,
J_t >= kappa w + Phi_i + p0 P. Lemma E and w >= 0 give P <= t w + 2A <= tb w + 2A, so
lambda_sub (P - tb w - 2A) <= 0 and

    J_t >= (kappa - lambda_sub tb) w + Phi_i + (p0 + lambda_sub) P - 2 lambda_sub A
        = (kappa - lambda) w + Phi_i + c P - 2 lambda_sub A.

Then c P >= c P_sel(i) and -2 lambda_sub A >= -2 lambda_sub A_hi. The coefficient of w is the same constant on
every sub-interval, so integrating over the cell and using Lemma 0 (int w = drop in [drop_lo, drop_hi]) gives the
claim. []

In the code, mode 0 is Lemma F (lambda_sub = lambda, w-coefficient kappa - lambda t_hi) and mode 1 is Lemma F2
(lambda_sub = lambda / tb, w-coefficient kappa - lambda). lambda = 0 is the arm 13b charge in both. Every pair gives
a valid bound, so the list (LAMBDAS = 0, 0.15, 0.4, 0.8, 1.5 in both modes, with arm 13a's 24 kappas: 216 pairs)
only decides how much is recovered.

## 2. The cells above 1/2

For t > 1/2 the centre may lie outside K_t (an oblique cone with apex at distance e from the centre loses it for
t > 1/(1 + e)), so no inradius law is used.
What remains holds for every body:

- Lemma 1' with the anchors (0, 1) and (1/2, r), where r <= rho_0(1/2) is the lower end of the frozen bin: the
  support function about the centre is concave in t at every height whether or not the centre is inside, and
  h_0(theta, s) >= rho_0(s). Anchors (s, rho_0(s)) for 0 < s < 1/2 add nothing beyond these two, because
  rho_0(s) >= 1 - 2s (1 - r) by concavity and the anchor bound is linear-fractional in s, so its maximum over s is
  at an end.
- Lemma A with Jensen: psi_kappa(Gamma(h)) is convex and nonincreasing in h (psi_kappa is convex and
  nondecreasing, Gamma convex and nonincreasing), the law of h has mass P and mean 2A/P <= 1 (because h <= 1 on
  K_t ⊆ D and int h dS = 2A for any origin), so its integral is at least P psi_kappa(Gamma(2A/P)). The code puts
  the whole mass P_i at the grid value at or above min(1, 2 A_hi / P_i), which is at or above the mean; the law
  table's "low" regime is exactly that point mass.
- Lemma C with rho = 1: M(P, 1) = P, and P >= 2A for any convex set in D, so no interval that holds a level is
  skipped.
- Lemma P without the inradius: P >= 2 sqrt(pi A) and P <= Q(A); A(t)/(1 - t)^2 nondecreasing (every body).
- Lemmas E, F and F2 (every body).

The slope index is not used above 1/2, so it is forgotten at node K (the minimum over it is kept), which can only
lower the value.

## 3. Theorem 13c

**Theorem 13c.** Let V_c be the value of the programme of NOTE-ARM13B-DP.md with (i) the Theorem H frame below 1/2
(mask r_b >= 1 - 2 t_k, lower chord to (1/2, 0), Lemma P with rho_lo = max(r (1/2 - t_hi)/(1/2 - t_lo), 1 - 2 t_hi));
(ii) the frozen inradius bin, the forgotten slope index and the Jensen cells of Section 2 above 1/2; and (iii) every
cell charged by the best pair of Lemma F or F2. Then J_inf(u) >= V_c - 1e-9 (1 + |V_c|) for **every** admissible u.

*Proof.* Put A(t_k) and rho_0(t_k) (k <= K) in their bins, s_k from Lemma S, and keep the bin of rho_0(1/2) for
k > K. Every state and transition of this index path is admitted: the area tests hold for every body
(COUPLED-BOUND.md; Lemma H (b) gives A >= pi (1 - t)^2), and the inradius tests hold for every body at t <= 1/2 by
Lemma H and Section 2 of NOTE-ALLBODIES-HALF.md. For each cell, the charge of each pair is a lower bound on
int_cell J_t by Lemma F or F2 (below 1/2 with the inradius law, above with Jensen), so the best pair is too. Sum
over cells. []

## 4. What the programme reports

Each configuration reports its floor, the charges of five known bodies (the cone, the ceiling-path hull body, the
radial optimum, and oblique cones with apex at distance 1/2 and 1 from the centre; the last two are outside C0 and
test the all-bodies claims), and the programme's own cheapest index path, recovered exactly from int16
back-pointers. The path's cell charges are recomputed from fresh tables and must add up to the value (gate L3).

## 5. What it still leaves out (each sound to leave out)

Bogosel's maximal-perimeter cap (the elementary Q(A) is used); the Brunn-Minkowski transition constraints of
COUPLED-BOUND.md; the inradius about the top point above 1/2 (open, NOTE-ALLBODIES-HALF.md Section 5); and the
coarse grids of arm 13b (N = 12 or 16 heights, 768 area bins). The area-drop rounding of arm 13b costs about
kappa h per cell. The coupled floor's own resolution study went 1.376, 1.404, 1.418 at 50, 100, 200 heights
(results10), so a programme at 12 to 16 heights is not expected to beat 1.4179 yet. The pilot measures how much the
inradius and the coupling give together, and where the cheapest path sits, before a long run on Inspiron.

## Prior work

Searches on 2026-12-01 about 08:45 UTC (the open web and arXiv, two queries on lower bounds for the infinite-height
Newton problem) found no published lower bound besides MV2's own repository. Closest: Lokutsievskiy, Wachsmuth and
Zelikin (arXiv:2009.12128; existence and upper bounds only) and the survey arXiv:2511.01041. Lagrangian
multipliers, Jensen's inequality and dynamic programming are standard; their use here is MV2's own method.
