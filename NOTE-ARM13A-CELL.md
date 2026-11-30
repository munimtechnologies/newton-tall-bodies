# Note (arm 13a): a sound per-cell inradius bound

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
**no human has checked this note.** Proved by hand. The code is `lemma_b.py`, the tests are `test_lemma_b.py`, the
path check is `arm13a_paths.py`, and the pre-registration is PREREG-ARM13A.md. When this note was written, none of
them had been run.

Notation as in NOTE-ARM11-INRADIUS.md and NOTE-ARM13-DESIGN.md. Here mu~(A, P, rho) is the law with distribution
function F(eta) = c_rho(eta) = 2 sqrt(eta^2 - rho^2) on [rho, m) and P from m on. psi_kappa and Gamma_t are as in
Lemma A, and Phi(A, P, rho) = int (g - psi_kappa(0)) dmu~(A, P, rho) for a fixed g = psi_kappa o Gamma_t.

NOTE-ARM13-DESIGN.md gave Lemmas A and B. Four things had to be settled before code could charge a cell soundly.
They are Lemmas 0, B', C and the sub-interval scheme below.

## Lemma 0 (the area drop is the integral of w)

For an admissible u (concave, 0 <= u <= 1, finite J_inf), A(t) is absolutely continuous on [0, 1], so
int_a^b w dt = A(a) - A(b) exactly.

*Proof.* For s < t < r and lambda = (t - s)/(r - s), concavity gives K_t ⊇ (1 - lambda) K_s + lambda K_r. By
Brunn-Minkowski, f = sqrt(A) is concave on [0, 1). It is nonincreasing and bounded, so f(x) - f(0) = int_0^x f' for
x < 1, and monotone convergence gives f(1-) - f(0) = int_0^1 f'. Finite J_inf forces |{u = 1}| = 0. That set is
convex, so if it had positive area it would have interior points, where grad u = 0 and the integrand of
J_inf = int |grad u|^(-2) dx is infinite. Hence f(1-)^2 = |{u >= 1}| = 0 = f(1)^2, so f is absolutely continuous on
[0, 1], and so is A = f^2. []

This also closes a gap that a reader could raise against COUPLED-BOUND.md and FINITE-BOUND.md: their Jensen steps
treat the drop A(t_i) - A(t_(i+1)) as int w dt. For a merely monotone A, a singular part would make
int w dt < drop, and the inequality would run the wrong way for a lower bound. Lemma 0 rules that out. The
finite-height case is the same argument with the base of the body in place of the disk.

## Lemma B' (Lemma B without the existence caveat)

Lemma B compares laws mu*(A, P, rho) that exist, meaning rho P <= 2A <= M(P, rho), where M is defined in Lemma C.
The cell bound moves (A, P, rho) to a corner of a box, and that corner may lie outside this domain. Extend mu~ by
clamping the atom position m: m = rho if rho P >= 2A ('low', all mass at rho); m = the top of the reachable range
if 2A > M(P, rho) ('high', F = min(P, c_rho) with support in [rho, 1]); otherwise m solves the mean equation
('interior').

**Claim.** For g = psi_kappa o Gamma_t (convex and nonincreasing in h, with g(1) = psi_kappa(0) because
Gamma_t(1) = 0 when every anchor has r <= 1), Phi is nonincreasing in A, nonincreasing in rho and nondecreasing in
P on the whole quadrant, and it equals the Lemma B value on the domain.

*Proof.* Phi is continuous because m is continuous across the regime boundaries. Monotonicity in each coordinate,
regime by regime:

- *In A.* Interior: B3. Low and high: m does not depend on A, so Phi is constant.
- *In rho.* Interior: B2 (convex order, applied to the convex function g - psi(0)). Low:
  Phi = P (g(rho) - psi(0)), nonincreasing. High: F = min(P, c_rho) decreases pointwise in rho, so the law grows
  stochastically and the integral of a nonincreasing function falls.
- *In P.* Integration by parts with (g - psi(0))(1) = 0 gives Phi = int_rho^1 F(eta) (-g'(eta)) d eta, with
  -g' >= 0. F increases pointwise in P in every regime: interior by B4, high because min(P, c_rho) does, and low
  because F = P 1[eta >= rho].

A continuous function that is monotone on each piece of a finite partition of a line is monotone on the whole
line. Moving one coordinate at a time from (A(t), P(t), rho(t)) to the corner (A_hi, P_i, rho') with
A_hi >= A(t), P_i <= P(t) and rho' >= rho(t) therefore never raises Phi. []

Rounding: the code solves the mean equation with the atom rounded so the mean is at least 2A. That is the law at
a slightly larger A, so by the claim it can only lower Phi.

## Lemma C (empty P-intervals)

Let M(P, rho) = P - int_rho^1 min(P, c_rho(eta)) d eta, the largest mean of any law with mass P, support in
[rho, 1] and the flat-contact constraint of Lemma 3. Then dM/dP = 1 - |{eta in [rho, 1] : c_rho(eta) > P}| >= 0, and
M increases in rho, because c_rho decreases in rho and the interval [rho, 1] shrinks. Every real level satisfies
2A(t) <= M(P(t), rho(t)). So if M(P_n, rho_up) < 2 A_lo, no level in the cell has P in [P_i, P_n], and that
interval may be skipped. The code skips only when M (1 + 1e-9) < 2 A_lo.

## The sub-interval scheme (where concavity enters)

Proposition D of NOTE-ARM13-DESIGN.md says the gain needs rho(t) <= r0 - sigma (t - t_k), with
sigma = max(0, (rho_lo(t_(k-1)) - rho_up(t_k)) / Delta) and r0 = rho_up(t_k). A single rho bound for the whole cell
loses this, because at t = t_k it equals r0 and the anchor at t_k drops out. So split the cell into sub-intervals
[ta, tb]. For every t in [ta, tb]:

- Gamma_t >= Gamma_tb pointwise. Gamma is nonincreasing in t, and every anchor has s <= t_k < tb.
- rho(t) <= rho_up(ta) := r0 - sigma (ta - t_k), and rho(t) <= 2A(t)/P(t) <= 2 A_hi / P_i whenever P(t) >= P_i.
- A(t) <= A_hi.

So J_t - kappa w(t) >= int (psi(Gamma_tb) - psi(0)) dmu~(A_hi, P_i, min(rho_up(ta), 2A_hi/P_i)) + psi(0) P_n
for the P-interval holding P(t). This uses B1, then Lemma B', then psi(0) <= 0 with P(t) <= P_n. Taking the least
value over the non-empty intervals and integrating over the cell (Lemma 0 for the kappa term, with the lower drop
bound when kappa >= 0 and the upper one when kappa < 0) gives the bound that `cell_bound` returns. In the second
and later sub-intervals the anchor at t_k gives Gamma >= sigma (ta - t_k)/(tb - t_k) at the bottom of the support.
This tends to sigma as the sub-intervals shrink, which is the discrete form of Proposition 2 of
NOTE-ARM11-INRADIUS.md.

## What sigma, r0 and the anchors may be in a programme

rho is concave on [0, 1] with rho(0) = 1: h(theta, .) is concave with h(theta, 0) = 1 by the inclusion
K_s ⊇ (1 - s/t) D + (s/t) K_t, and a minimum of concave functions is concave. rho is also nonincreasing. So the
right tangent at t_k lies below the chord over [t_(k-1), t_k], which justifies r0 and sigma above. An anchor may
use any lower bound on rho(s) at a grid height s <= t_k. In a programme whose state holds the indices of
rho(t_(k-1)) and rho(t_k), use the lower grid values for the anchors and for rho_lo(t_(k-1)), and the upper grid
value for r0.

## What the cell bound does with kappa (no hidden loss beyond convexification)

For a fixed level, let Phi_lvl(w, P) be the best per-level bound (the water-filling primal over mu~). Then
L_kappa(P) := int psi_kappa(Gamma) dmu~ = inf_w [Phi_lvl(w, P) - kappa w] by duality. Taking the max over kappa of
kappa w + inf_P L_kappa(P) gives exactly the convex envelope in w of phi(w) = inf_P Phi_lvl(w, P), evaluated at
the cell's mean w. So taking kappa per cell and the least value over P inside loses only (a) the convexification of
phi, (b) the finite kappa list, and (c) the sub-interval and P-grid brackets. arm13a_paths.py measures the total
of these losses on the path that sets the old ceiling.

## Prior work

As in NOTE-ARM13-DESIGN.md: convex-order comparison by the cut criterion, Lagrangian duality for a convex cost
under a linear constraint, and Brunn-Minkowski concavity of sqrt(area) along a concave function's level sets are all
standard. What is new here is their use in MV2's lower-bound programme. Searches on 2026-11-30 (arXiv, Google
Scholar, GitHub, the open web) found no published lower bound for the infinite-height problem.
