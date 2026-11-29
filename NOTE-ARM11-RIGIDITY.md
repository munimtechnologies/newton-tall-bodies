# Why level-by-level floors are weak: a rigidity theorem and an exact loss on the ceiling path

Written 2026-11-29 at about 06:40 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. **No human has checked this note.** It was written by hand, without running
code, and before any output of arm 9 or arm 10 existed. (Neither had started on Inspiron: at
06:05 UTC there was no `results9` folder and the launch was still queued.)

Setting and notation as in LOWER-BOUND.md and COUPLED-BOUND.md: D is the open unit disk, u: D ->
[0, 1] is concave with sup u = 1, J_inf(u) = int_D |grad u|^(-2) dx, K_t = {u > t}, A(t) = |K_t|,
P(t) = Per(K_t), L(t) = length of the level line {u = t} in D. h(theta, t) is the support function
of K_t, S_t its surface-area measure (in the plane, dS_t = (h + h_theta_theta) dtheta) and
v(theta, t) = -d+h/dt the right derivative, which exists everywhere because t -> h(theta, t) is
concave (K_((1-l)a+lb) contains (1-l)K_a + l K_b). Write m(t) = (int v dS_t)/P(t) and
vbar(t) = (1/2pi) int v dtheta.

## 1. Three facts used below

(F1) **v is the inverse slope.** If x is on the level line {u = t}, u is differentiable at x with
p = grad u(x) != 0, and e = -p/|p| is the outer normal there, then v(theta_e, t) = 1/|p|.
*Proof.* For s > t, concavity gives u(y) <= t + p.(y - x), so every y in K_s has
e.y < e.x - (s - t)/|p|, hence v >= 1/|p|. And u(x - eta e) = t + |p| eta + o(eta) > s once
eta > (s - t)/|p| + o(s - t), so v <= 1/|p|.

(F2) **P and A move by v.** P(t) = int h dtheta (Cauchy), so P'(t) = -2 pi vbar(t) wherever P is
differentiable (the difference quotients decrease monotonically to v). By the coarea formula and
(F1), at a.e. t, -A'(t) = int_{u = t} |grad u|^(-1) dH^1, and this equals int v dS_t = m P when
the part of dK_t that lies on the circle dD has length zero.

(F3) **v is upper semicontinuous in theta**, as the decreasing limit of the continuous difference
quotients (h(., t) - h(., s))/(s - t).

## 2. Proposition 1 (rigidity)

*If equality holds in steps 1-2 of LOWER-BOUND.md at almost every level, that is, |grad u| is
constant H^1-almost everywhere on almost every level line and L(t) = P(t), then every K_t is a disk
centred at 0, u is radial, and J_inf(u) >= 27 pi/32 = 2.6507.*

Since 27 pi/32 is above the certified record 2.13980345 (GRADE-RUN8.md), **the Hoelder step of
Theorems 1 and 2 is strict on a set of levels of positive measure for every body that beats the
record, and in particular for the optimum.** The loss cannot be removed by better perimeter bounds.
It has to be bounded from below.

*Proof.* Fix a level t < 1 at which (F2) holds and v = m S_t-almost everywhere. Since K_t has
interior, every gap (theta_1, theta_2) of supp S_t has width alpha < pi, and dK_t has a corner x
there, so h(., t) = x.e_theta on the gap. For s > t, K_s lies in the wedge
{z : z.e_(theta_i) <= h(theta_i, s), i = 1, 2}, whose support function on the gap is the sinusoidal
chord through the two end values. Subtracting, the difference quotient at s, and therefore v, is
at least the sinusoidal chord of its end values a = v(theta_1, t) and b = v(theta_2, t). The ends
lie in supp S_t, where every neighbourhood carries S_t-mass and so contains points with v = m;
by (F3), v >= m on all of supp S_t, in particular a, b >= m. On the gap
the chord is then at least m cos(theta - mid)/cos(alpha/2) >= m. So v >= m everywhere and vbar >=
m. The isoperimetric deficit delta(t) = P^2/(4 pi) - A therefore satisfies

    delta'(t) = P P'/(2 pi) - A' = P (m - vbar) <= 0     for almost every t.

P is concave and sqrt(A) is concave (Brunn-Minkowski), so delta is locally absolutely continuous
on (0, 1). K_t increases to D as t -> 0 (a nonnegative concave function that vanishes inside D is
identically 0), so delta(0+) = 0, and with delta >= 0 we get delta = 0: every K_t is a disk
B(c(t), r(t)). Then v = -c'(t).e_theta - r'(t), which is constant in theta only if c' = 0, so
c(t) = lim_(s->0) c(s) = 0. A radial concave u with total drop at most 1 has J_inf =
2 pi int_0^1 r/u'(r)^2 dr >= 27 pi/32 (Euler-Lagrange: |u'| = (4/3) r^(1/3)). QED.

## 3. Proposition 2 (the arm-10 ceiling path is a real body, and it costs 2.2609)

NOTE-ARM10-CEILING.md showed that the area path A(t) = pi (1 - t), with perimeter
P(t) = pi (2 - t), costs pi/2 in Theorem 2. **That path is exactly the level-set profile of the hull
of D and the centred horizontal segment of half-length l = pi/4 at height 1:** its level sets are
(1 - t) D + t [-l, l] x {0}, so A = pi (1 - t)^2 + 4 l t (1 - t) = pi (1 - t) and P = 2 pi (1 - t)
+ 4 l t = pi (2 - t). It meets (4c) with equality, and everything in Lemma 5 holds because it is a
real body. Its true drag, from the support-function form, is

    J = (1/2) int (1 - l|cos theta|)^3 dtheta + 2 l = pi - 4l + (3 pi/2) l^2 - (4/3) l^3,

which at l = pi/4 is **7 pi^3/96 = 2.260874**. So on this one area profile Theorem 2 loses
7 pi^3/96 - pi/2 = **0.690** (30.5 %), and all of it is the Hoelder step. Level by level, the
body pays (1 - t) I + t pi, with I = 7 pi^3/48 - pi = 1.380, against the bound's pi/(2 - t)^2:
the ratio is 1.76 at the base (t = 0) and 1 at the top. **The loss sits at the bottom of the body**,
where the level line is still the full circle but the inverse slope v = 1 - (pi/4)|cos theta|
already varies between 0.215 and 1. A floor that couples heights has to charge for this.

## 4. Two inequalities for a stronger floor (arm 11 design, nothing computed)

(a) **Hoelder with a remainder.** For v >= 0 and any probability measure,
E[v^3] >= m^3 + 2 m Var(v), because v^3 - m^3 - 3 m^2 (v - m) = (v - m)^2 (v + 2m). So the cost at
level t is at least (-A')^3/P^2 + 2 m P Var_(S_t/P)(v).

(b) **Non-roundness only grows where v falls below m.** With tau_t the measure that is dtheta on
supp S_t plus mass tan(alpha/2) at each end of each gap of width alpha,

    delta'(t) <= (P/(2 pi)) int (m - v)_+ dtau_t     for almost every t.

*Proof.* On supp S_t, int (m - v) dtheta <= int (m - v)_+ dtheta. On a gap the chord bound of
Section 2 gives int_gap v >= (a + b) tan(alpha/2), and alpha <= 2 tan(alpha/2), so
int_gap (m - v) <= ((m - a)_+ + (m - b)_+) tan(alpha/2). QED.

Together: a large perimeter needs a large deficit delta (P^2 <= 4 pi (A + delta)), delta has to be
built up from delta(0) = 0, building it needs v below m on a set of positive tau_t-measure, and that
costs through (a). The missing link is that (a) weighs by S_t and (b) by tau_t. By Cauchy-Schwarz
the step costs sqrt(int kappa dtau_t), where kappa = dtau_t/dS_t is a generalised curvature, and we
have no a-priori bound on it. Getting one (or a time-integrated substitute, since short facets with
large kappa disappear quickly) is the open step. If it works, the reduced problem is a control
problem in the state (A, delta) that a dynamic programme can solve with the same rounding rules as
Lemma 6. The screwdriver family, the cone and the radial optimum are the test cases.

## 5. What is known, and what is new here

* The Legendre dual is not new. Lokutsievskiy and Zelikin (arXiv:1905.02028; also 1709.00241) map
  the problem bijectively onto convex functions u* with s_Omega <= u* <= s_Omega + M. At infinite
  height this gives min J_inf = inf int |y|^(-2) dMA(Phi) over convex Phi with |y| <= Phi <= |y| + 1.
  The one-scale bound from it, |{|grad u| < R}| >= pi (1 - 1/R)^2 (from Phi(0) = 1 and Phi >= |y|),
  is sharp at each R (the cone truncated at height 1 with slope R) but only gives pi/6 when
  integrated, through J_inf = int_0^inf 2 R^(-3) |{|grad u| < R}| dR. That is another per-level
  ceiling.
* We did not find the support-function form J_inf = int int v^3 dS_t dt, Proposition 1,
  Proposition 2 or the inequalities of Section 4 in LWZ (arXiv:2009.12128), LZ (1905.02028,
  1709.00241), the 2025 survey (arXiv:2511.01041) or the 2026 papers 2605.17096 and 2608.17783.
  The support-function form may be folklore. We claim no priority for it, only for its use here.
* Proposition 1 is elementary. Its use is diagnostic: it shows that the pi/2 ceiling and the gap to
  2.1398 are not caused by the perimeter bound. They come from treating the levels one at a time.
