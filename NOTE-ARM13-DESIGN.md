# Note (arm 13 design): a sound cell bound with the inradius, and why the state must be three-dimensional

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0. Written by AI agents working in MV2's name; **no human has checked
this note.** Everything here is proved by hand. Nothing in it has been coded or run. It is a design note for arm 13,
not a pre-registration and not a result.

Notation as in NOTE-ARM11-INRADIUS.md: u concave on the unit disk D, 0 <= u <= 1, K_t = {u > t}, h(theta, t) its
support function about the centre, S_t its surface-area measure, v = -d+h/dt >= 0, A = |K_t|, P = per K_t,
w = -A' = int v dS_t (a.e. t), rho(t) = min_theta h(theta, t), mu_t = the law of h under S_t (mass P, mean
int h dmu_t = 2A, support in [rho, 1]), and J_inf = int_0^1 int v^3 dS_t dt.

GRADE-INRADIUS.md confirmed that on the pi/2 ceiling path the inradius lemmas raise the cost to 1.6727. To turn
that into a floor we need a dynamic programme (DP) whose cells are charged soundly. The earlier programmes used
the Hoelder cost w^3/P^2 and the coupling P <= t w + 2A. Both tie P to w, and the proofs leaned on convexity in w
(Lemma F2 of FINITE-BOUND.md). The inradius cost is a water-filling over a distribution, so that route is
awkward. Below, Lemma A removes the difficulty, Lemma B gives every monotonicity the cell bound needs, and
Proposition D shows what the state has to carry.

## Lemma A (dual linearisation)

For x >= 0 and kappa real, let psi_kappa(x) = min over v >= x of (v^3 - kappa v). So psi_kappa(x) = x^3 - kappa x
when x^2 >= kappa/3, and psi_kappa(x) = -2 (kappa/3)^(3/2) otherwise (that case only arises for kappa > 0). Then
psi_kappa is convex and nondecreasing on [0, inf).

Let Gamma_t(h) = max(0, sup over anchors s < t of (rho(s) - h)/(t - s)). This is a convex, nonincreasing function of h.
**For every kappa and almost every t,**

    J_t := int v^3 dS_t  >=  kappa w(t) + int psi_kappa(Gamma_t(h)) dmu_t.

*Proof.* Pointwise, v(theta, t) >= Gamma_t(h(theta, t)) (Lemma 1' of NOTE-ARM11-INRADIUS.md, with v >= 0), so
v^3 >= kappa v + psi_kappa(Gamma_t(h)). Integrate against S_t and use int v dS_t = w. []

Two consequences:

- The bound is **linear in w**. Over a cell [t_k, t_(k+1)] with kappa held fixed, int kappa w dt = kappa (A(t_k) -
  A(t_(k+1))) exactly. With kappa >= 0 we use the grid's lower bound on the drop, and with kappa < 0 its upper bound.
  No Jensen step in time is needed.
- Every coupling inequality is now built in. Since Gamma_t is linear in h for one anchor,
  int (rho(s) - h)/(t - s) dmu_t = (rho(s) P - 2A)/(t - s). If this exceeds w, then letting kappa -> -inf drives the
  right side to +inf. So the generalised coupling (GC) of NOTE-ARM11-INRADIUS.md, including the old P <= t w + 2A
  (anchor s = 0, rho(0) = 1), is enforced by the choice of kappa rather than by a constraint on P. **The range of P
  no longer depends on w.** It is only [2 pi rho, min(Pmax(A), 2A/rho)].

The loss is that kappa is fixed per cell (and taken from a finite list) instead of per level. On a smooth path this
costs O(cell width).

## Lemma B (the extremal distribution and its monotonicity)

Fix A, P and rho with 2 pi rho <= P <= 2A/rho, and let c_rho(eta) = 2 sqrt(eta^2 - rho^2). Admissible laws mu have mass
P, mean 2A, support in [rho, 1], and mu([rho, eta]) >= min(P, c_rho(eta)) (Lemma 3 of NOTE-ARM11-INRADIUS.md). Let
mu* = mu*(A, P, rho) have distribution function F*(eta) = c_rho(eta) on [rho, m) and P from m on, with m fixed by the
mean equation

    G(rho, m) := P m - int_rho^m c_rho(eta) d eta = 2A.

**(B1) mu* is the smallest admissible law in convex order.** For x < m, int^x F >= int^x c_rho = int^x F*. For
x >= m, int^x F* = P x - 2A <= P x - int min(h, x) dmu = int^x F. Equal mass and mean finish the proof. So for every
convex g, int g dmu >= int g dmu*. (NOTE-ARM11-INRADIUS.md used this; here it is written out.)

**(B2) mu* decreases in convex order as rho grows.** dG/drho = int_rho^m 2 rho / sqrt(eta^2 - rho^2) d eta > 0 and
dG/dm = P - c_rho(m) >= 0, so a larger rho' gives a smaller m'. Then F*_(rho') - F*_rho is <= 0 below m' (where
c_(rho') <= c_rho, and both laws vanish below their own rho) and >= 0 on [m', m). It crosses zero once, from below,
and the means are equal, so int^x (F*_(rho') - F*_rho) <= 0 for every x. Hence mu*_(rho') <=_cx mu*_rho.

**(B3) mu* increases stochastically with A** (fixed P and rho): a larger mean moves m up, and F* goes down
pointwise.

**(B4) F* increases pointwise with P** (fixed A and rho): dm/dP = -m/(P - c_rho(m)) < 0, so F*_P >= F*_(P') for
P > P'. Hence for every g >= 0 that is nonincreasing, int g dmu*_P = g(1) P + int F*_P (-g') d eta is nondecreasing
in P.

**Use.** Put g = psi_kappa o Gamma_t. It is convex and nonincreasing in h, and g - psi_kappa(0) >= 0. Then

    int g dmu_t >= int g dmu*(A, P, rho)                        (B1)
                = int (g - psi_kappa(0)) dmu* + psi_kappa(0) P.

The first term is nonincreasing in rho (B2) and in A (B3) and nondecreasing in P (B4). The second is nonincreasing
in P, because psi_kappa(0) <= 0. Gamma_t is nonincreasing in t for every anchor. So, over a cell where
t <= t_(k+1), A(t) <= A_hi and rho(t) <= rho_hi, and for P in a grid interval [P_i, P_(i+1)]:

    int g dmu_t >= int (g_(t_(k+1)) - psi_kappa(0)) dmu*(A_hi, P_i, min(rho_hi, 2A_hi/P_i)) + psi_kappa(0) P_(i+1).

(The step to rho = min(rho_hi, 2 A_hi / P_i) is valid because the true rho satisfies rho <= 2A/P <= 2 A_hi / P_i.)
Minimising over the finitely many P-intervals covering [2 pi rho_lo, min(U(A_hi), 2 A_hi / rho_lo)] gives a
rigorous per-cell lower bound. The integral against mu* has a monotone integrand, so lower Riemann sums in the
variable eta = rho cosh(s) are rigorous with a stated float margin.

## Proposition D (a state of area and one inradius is not enough)

Suppose the DP state at node k is (A_k, rho_k) and the cell bound may use anchors only at s = 0 and s = t_k. In the
cell [t_k, t_(k+1)] nothing in the state bounds rho(t) above by less than rho(t_k). The bound of Lemma B must
hold for the worst rho, and by (B2) that is the largest. With rho(t) = rho(t_k), every h >= rho(t_k), so the anchor
at t_k gives Gamma <= 0 and drops out. What is left is the anchor at s = 0. Then the adversary's tangential path
(rho(t) = r(t) = 2(1 - t)/(2 - t), a centred tangential polygon at every level, A = pi(1 - t), P = pi(2 - t),
w = pi) is feasible. r is concave and decreasing, r >= 1 - t, and the cost at a point mass is exactly Hoelder's.
**So such a programme still has the pi/2 ceiling.**

**What fixes it is concavity, which needs two consecutive inradii in the state.** For a concave, nonincreasing rho and
t in [t_k, t_(k+1)] (equal steps Delta),

    rho(t) <= rho(t_k) - (rho(t_(k-1)) - rho(t_k)) (t - t_k) / Delta,

because a concave function lies below its right tangent at t_k, and its right slope at t_k is at most the slope of
its chord over the previous cell [t_(k-1), t_k]. With the state
(A_k, rho_(k-1), rho_k) and the anchor at t_k, the directions where h is close to rho(t) get
v >= (rho(t_k) - rho(t))/(t - t_k) >= (rho(t_(k-1)) - rho(t_k))/Delta. On the tangential path this is about
|r'(t)| = 2/(2 - t)^2, so the flux needed is at least |r'| P = 2 pi/(2 - t) > pi = w, and the path becomes infeasible
(the discrete form of Proposition 2 of NOTE-ARM11-INRADIUS.md). Grid rounding must use the upper grid value for
rho(t_k) and the lower one for rho(t_(k-1)).

## Cost of the three-dimensional programme, and the plan

- State (A_j, rho_a, rho_b). Transitions to (A_j', rho_b, rho_c) with j' <= j and c <= b. The cell cost is the
  maximum over a list of kappa of [kappa x (drop bound) + Delta x L_kappa], where L_kappa is the Lemma B bound for
  (k, A_j, rho_a, rho_b, rho_c). L_kappa does not depend on A_j', which keeps the table to
  N x nA x n_rho x band^2 x n_kappa entries.
- At N = 50, nA = 400, n_rho = 60, a drop band of 6 and 16 values of kappa, that is about 7e8 table entries, each
  needing a short minimisation over P and a quadrature. That is too slow in pure Python on any of MV2's machines. It
  needs vectorised code (numpy or torch, block by block) and probably the Blade's GPU. Drops outside the band must
  be allowed, at a cost charged with the anchor at s = 0 only, so that the band never cuts off a true path.
- Gates to pre-register before any run: (i) the cone, the radial optimum and the hull of D with a centred segment of
  half-length pi/4 have index paths whose cost is at most their true drag; (ii) on the ceiling path the programme's
  cost is between pi/2 and 1.6727 plus the grid slack; (iii) with the inradius parts switched off, the programme
  reproduces the old coupled value on the same grid, up to the kappa-list loss, which must be reported.
- Honest prior for the outcome: the old coupled programme reached 1.417 on its finest grid and sits about 0.04
  below its own limit at a 50-step grid. A coarse three-dimensional grid will lose more. A new floor above 1.45
  needs the true value V' to be well above that, which the ceiling-path number (1.6727) allows but does not show.

## Prior work

Convex-order comparison by the single-crossing (cut) criterion and Lagrangian lower bounds for a convex cost under
a linear constraint are standard. Searches on 2026-11-29 and 2026-11-30 (arXiv, Google Scholar, GitHub) found no
published lower bound for the infinite-height problem, so no published programme of this kind exists. Everything
here concerns MV2's own method (COUPLED-BOUND.md, NOTE-ARM10-CEILING.md, NOTE-ARM11-RIGIDITY.md,
NOTE-ARM11-POINTWISE.md, NOTE-ARM11-INRADIUS.md, GRADE-INRADIUS.md).
