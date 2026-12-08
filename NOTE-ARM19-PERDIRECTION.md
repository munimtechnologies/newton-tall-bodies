# NOTE-ARM19-PERDIRECTION: per-direction floors fail. Conjecture C-T2 is false, its weakening C-J is false at point tops, plus two exact families

MV2 of Munim, Inc., 2026-12-08. Text CC BY 4.0, code Apache-2.0. Derived by hand and desk-checked by
AI agents working in MV2's name; no human expert has checked it. Every closed form below is
re-checked numerically by the pre-registered job arm 19a (PREREG-ARM19A.md, arm19a.py). Nothing
here changes the proved floor 1.459 or the certified record 2.13980345235297630.

**Summary.** NOTE-ARM18-WARP §4 proposed conjecture C-T2: every body whose top is a centred
segment of half-length l has T2 ≥ T2_hull(l). It is **false**. Three exact bodies (§2) violate it, one of
them with T2 = −4/15 < 0. The natural weakening C-J, J ≥ JF(l) + T2_hull(l), is **false at l = 0**:
an explicit "ruffled" radial body (§5) has J = 27π/32 − 99π/12288 − 3π/81920 ≈ 2.625293 < 27π/32. So
no floor of the form "per-direction bound for T1 plus the hull's value of T2" holds at every l. Along
the way: the two-schedule family has a closed-form J (§1); Lemma U (§3) shows the segment hull at
l_h is the unique optimum when the disk shrinks linearly; and a power family (§4) is valid for all
q ≥ 1, has J = ∞ for q ≥ 3/2, and leaves the hull locally optimal in q at l_h.

## 0. Setting (as in NOTE-ARM17-SPLIT, NOTE-ARM18-WARP)

u concave on the unit disk D, 0 ≤ u ≤ 1, level sets S_t with support function h(θ, t), v = −h_t ≥ 0
nondecreasing in t, ρ = h + h_θθ ≥ 0, J = ∬ v³ρ dθ dt. Splitting (A): J = T1 + T2, T1 = ∬ h v³,
T2 = (3/2) ∬ v² ∂_t(h_θ²). Integrating by parts in θ (using v_θ = −h_θt) gives the shorter form

    T2 = ∬ v³ h_θθ dθ dt,                                                        (0.1)

which shows T2 is the correlation between v³ and the curvature excess h_θθ = ρ − h (∫ h_θθ dθ = 0).
There is no reason for it to be positive. JF(l) = (27/64) ∫ (1 − (l|cos θ|)^{4/3})³ dθ is the sharp
per-direction floor for T1 (NOTE-ARM18 §2).

## 1. Two-schedule bodies

Let T = [−e, e] be the unit segment (h_T = |cos θ|, ρ_T = 2(δ_{π/2} + δ_{−π/2})) and

    S_t = (1 − p(t)) D + b(t) T,    p(0) = b(0) = 0, p(1) = 1, b ≥ 0.

Then h = 1 − p + b|cos θ|, v = p′ − b′|cos θ|, h_θθ = b h_T″, ρ = (1 − p) + b ρ_T. The body is
admissible iff v ≥ 0 (b′ ≤ p′), and h is concave in t for every θ, i.e. p″ ≥ max(0, b″). The top is the
segment of half-length l = b(1). With A = p′, B = b′, and the moments ∫|cos| = 4, ∫cos² = π, ∫|cos|³ = 8/3,
∫cos⁴ = 3π/4:

    J = ∫₀¹ [ (1 − p)(2πA³ − 12A²B + 3πAB² − (8/3)B³) + 4 b A³ ] dt,               (1.1)
    T2 = ∫₀¹ b (3πA²B − 8AB² + (3π/4)B³) dt.                                       (1.2)

(The δ-masses of ρ_T sit at θ = ±π/2 where v = A; that gives the 4bA³ term.) Checks: p = t, b = lt gives
the hull, J = π − 4l + (3π/2)l² − (4/3)l³ and T2 = (3π/2)l² − 4l³ + (3π/8)l⁴. p = b/l = s(t) gives Lemma W.

## 2. C-T2 is false

All three bodies have p = t (A = 1), so admissibility reduces to b′ ≤ 1, b″ ≤ 0, b ≥ 0.

| body | b(t) | l | T2 | T2_hull(l) | J |
|---|---|---|---|---|---|
| E1 | t − t²/2 | 1/2 | 13π/32 − 8/15 = 0.742939 | 51π/128 − 1/2 = 0.751740 | 7π/4 − 16/5 = 2.297787 |
| E2 | t − 3t²/5 | 2/5 | 327π/1250 − 236/625 = 0.444240 | (156π − 160)/625 = 0.528141 | 83π/50 − 5368/1875 = 2.352111 |
| E3 | t − t² | 0 | −4/15 = −0.266667 | 0 | 3π/2 − 8/5 = 3.112389 |

E1 is 0.0088 below its hull value and E2 is 16% below. In E2 the straight part of the cross-section
grows past its final length (b peaks at 5/12 when t = 5/6) and then shrinks, so b′ < 0 near the top,
where every term of (1.2) is negative. E3 grows a straight part and takes it back to a point; its T2 is
negative. Hand derivation of E2 for p = t, b = l a: T2 = l²[3π∫aa′ − 8l∫aa′² + (3π/4)l²∫aa′³] with
a = (5t − 3t²)/2, ∫aa′ = 1/2, ∫aa′² = 59/80, ∫aa′³ = 9/8.

So C-T2 is false, and with it the floor route J ≥ min_l [JF(l) + T2_hull(l)] as NOTE-ARM18 §4 derived it.
Arm 18a's prediction D3 (C-T2 on the record body) still measures the record, but it can no longer
rescue the conjecture.

## 3. Lemma U: when the disk shrinks linearly, the segment hull is optimal

**Lemma U.** Among two-schedule bodies with p(t) = t, J is minimised exactly by the segment hull
b(t) = l_h t, l_h = (3π − √(9π² − 64))/8 = 0.555271, J = 2.145185.

Proof. With A = 1, (1.1) reads J[b] = ∫ [(1 − t) I1(b′) + 4b] dt, where I1(m) = ∫(1 − m|cos θ|)³ dθ =
2π − 12m + 3πm² − (8/3)m³ (valid for m ≤ 1). I1″(m) = 6π − 16m > 0 for m ≤ 1, so J is strictly convex on
the convex admissible set {b(0) = 0, b′ ≤ 1, b concave, b ≥ 0}, with b(1) free. For b = l_h t,
I1′(l_h) = −12 + 6πl_h − 8l_h² = −4. For any admissible direction η (η(0) = 0) the first variation is
∫ [−4(1 − t)η′ + 4η] dt = [−4(1 − t)η]₀¹ = 0. A stationary point of a strictly convex functional on a convex set is
its unique minimiser. ∎ (Gate G6 of arm 19a checks it numerically.)

Lemma W (p = s, b = ls) and Lemma U (p = t) both return the hull. Whether the joint (p, b) family can go
below 2.145185 is measurement M1 of arm 19a (prediction D2: no).

## 4. The power family

For q ≥ 1 and 0 < l ≤ 1 let g = 1 − t + t(l|cos θ|)^q and h = g^{1/q} (h^q is linear in t). q = 1 is the
segment hull. q = 4/3 makes every direction meet the per-direction T1 optimum, so T1 = JF(l) exactly.

**Admissible for every q ≥ 1.** h = g^{1/q} is concave in t since g is linear and 1/q ≤ 1. A direct
computation, with L = l^q, c = |cos θ| and s = sin θ, gives

    ρ = g^{1/q − 2} (1 − t) [ g + (q − 1) t L c^{q−2} s² ] ≥ 0.                       (4.1)

**J = ∞ for q ≥ 3/2.** Integrating in t exactly (substitute g), T2 per direction is
(3/q²) l² s² y^{2q−2} K, y = lc, K = ∫_a^1 (1 − g) g^n (1 − (1 − g)/q) dg with n = 4/q − 5 and a = y^q. As
θ → π/2, K ~ a^{n+1} = y^{4−4q}, so the integrand behaves like c^{2−2q}, which is integrable in θ iff q < 3/2.

**The hull is locally optimal in q at l_h.** Differentiating the exact per-direction forms at q = 1:

    dT1/dq = −∫ Q(y)(1 − y)² dθ,   dT2/dq = 3l² ∫ Q(y) sin²θ dθ,   Q(y) = (1 − y²)/2 + y ln y ≥ 0,
    D(l) := dJ/dq|_{q=1} = ∫₀^{2π} Q(l|cos θ|) [3l² sin²θ − (1 − l|cos θ|)²] dθ.         (4.2)

D(0) = −π (q > 1 helps when the top is a point: that is the radial optimum). By hand (Simpson, 7.5°
steps refined to 1.875° near θ = π/2), D(l_h) ≈ +0.0415 > 0. Since ∂J/∂l = 0 at the hull optimum,
the power family cannot beat the hull near q = 1. Arm 19a checks (4.2) by finite differences (G5) and
scans the grid (M2, prediction D3).

## 5. C-J is false at point tops: a ruffled radial body

The weakening C-J says J ≥ JF(l) + T2_hull(l) for every body with top half-length l. It survives every
body above: the hull (margin T1_hull − JF > 0), E1 to E3 by wide margins, and Lemma W's optimal warps (by
hand, margins +0.0099, +0.026, +0.058, +0.09 at l = 0.05, 0.1, 0.2, 0.4). At l = 0 it says that every
point-top body has J ≥ 27π/32, the radial optimum. That is false:

**Proposition R.** For x = 1 − t, k ≥ 2 and ε ≤ min(1/8, 1/(k² − 1)), the function
h(θ, t) = x^{3/4}(1 + ε(1 − x) cos kθ) is the support function of an admissible point-top body, and

    J = 27π/32 + ε² π [117/192 − (9/64)(k² − 1)] + ε⁴ (3π/4)(1 − k²)/40   (exactly).

For k = 3 and ε = 1/8: J = 27π/32 − 99π/12288 − 3π/81920 = 2.625293 < 27π/32 = 2.650719.

Proof. Admissibility: ρ = x^{3/4}(1 − ε(k² − 1)(1 − x) cos kθ) ≥ 0. h_xx = −(3/16)x^{−5/4}(1 + ε cos kθ) −
(21/16)ε x^{−1/4} cos kθ ≤ 0 iff 21εx ≤ 3(1 − ε) when cos kθ = −1, which holds on [0, 1] for ε ≤ 1/8. Also
h_x = x^{−1/4}(3/4 + ε cos kθ (3/4 − 7x/4)) > 0, h(·, 0) = 1 and h(·, 1) = 0. The value: put η = x^{3/4}(1 − x),
v = v₀ + εη_x cos kθ with v₀ = (3/4)x^{−1/4}, and ρ = x^{3/4} + ε(1 − k²)η cos kθ. Expand v³ρ in ε. The order-1
and order-3 terms carry ∫cos kθ = ∫cos³kθ = 0. Order 2 gives π∫[3v₀η_x²x^{3/4} + 3(1 − k²)v₀²η_xη]dx =
π[(9/4)(13/48) + (27/16)(1 − k²)/12]. Order 4 gives (3π/4)(1 − k²)∫η_x³η dx = (3π/4)(1 − k²)/40. With
z = x these are polynomial integrals: ∫(3/4 − 7z/4)²dz = 13/48, ∫(3/4 − 7z/4)(1 − z)dz = 1/12, and
∫(3/4 − 7z/4)³(1 − z)dz = 1/40. ∎ (Gate G3 checks the closed form by exact quadrature.)

Over k = 2…6 at the largest admissible ε, k = 3 gives the lowest J (k = 2 raises J; k = 4, 5, 6 give about
2.6298, 2.6357, 2.6396). This is the infinite-height, point-top analogue of Brock, Ferone and
Kawohl's 1996 observation that Newton's radial body has an admissible direction of negative second
variation. The contribution here is only the explicit body with its exact value.

## 6. The C-J right-hand side, corrected

By hand (Gamma-function moments ∫|cos|^{4/3} = 3.642981, ∫|cos|^{8/3} = 2.800633), JF(l) + T2_hull(l) =
2.1025, 2.0716, 2.0688, 2.0678, 2.0696, 2.0815 at l = 0.40, 0.48, 0.50, 0.52, 0.55, 0.60. The minimum
is about **2.068 near l ≈ 0.52**, not "about 1.9" as NOTE-ARM18-WARP §4 said. That was an arithmetic
slip in the hand estimate. Arm 19a tabulates it (M4, prediction D4).

## 7. What it means

- Per-direction floors have now failed in three forms. The Hölder-only route is capped near 1.483 by the
  ridge (NOTE-ARM17-RIDGE). C-T2 fails at every tested l (§2). C-J fails at l = 0 (§5). The cause is
  the same each time: T2 = ∬ v³h_θθ can be made small or negative by correlating speed with curvature
  across directions. That is a coupling between directions which any per-direction argument throws
  away.
- Not refuted: the global statement "J ≥ about 2.07 for every body". No known body comes near it
  (record 2.1398), and the l = 0 counterexample to C-J sits at J ≈ 2.625. A route to it must bound the
  ruffling modes. The cos 3θ mode is the one Proposition R shows to be unstable.
- The upper-bound side: Lemmas W and U, and the power family near q = 1, all return the segment hull.
  The record's 0.0097 edge over its own hull needs shapes outside these families. M1 tests the joint
  two-schedule family.
- Dead-end register additions: C-T2, C-J per-l, power family near the hull, Lemma U's family.

## 8. Prior work (searched 2026-12-08)

Lokutsievskiy, Wachsmuth and Zelikin, arXiv:2009.12128 (the infinite-height problem, the segment hull,
non-radial optimality). Brock, Ferone and Kawohl, Calc. Var. PDE 4 (1996) 593–599 (Newton's radial
body has a negative second-variation direction, at finite height). Lachand-Robert and Peletier, Math.
Nachr. 226 (2001) (developable bodies with polygonal tops). Plakhov, arXiv:2511.01041 (survey). Wachsmuth,
arXiv:2511.09177. Lokutsievskiy and Plakhov, arXiv:2608.17783 (a 2D oscillating-body problem, no
lower bounds). None states the two-schedule closed forms (1.1)–(1.2), Lemma U, the power family's
validity, divergence and derivative (4.1)–(4.2), or Proposition R's exact value. The claims are
small: they close two conjectures of MV2's own and map where the per-direction method cannot go.
