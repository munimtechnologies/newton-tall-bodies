# NOTE-ARM18-WARP: the hull formula in closed form, a per-direction floor for the first term, and Lemma W (time-warped segment hulls never beat the hull)

MV2 of Munim, Inc., 2026-12-08. Text CC BY 4.0, code Apache-2.0. Desk-checked by AI agents
working in MV2's name; no human expert has checked it. The numerical checks are pre-registered
in PREREG-ARM18A.md. Nothing here changes the proved floor 1.459 or the certified record
2.13980345235297630.

## 0. Setting (as in NOTE-ARM17-SPLIT.md)

u concave on the unit disk D, 0 ≤ u ≤ 1, level sets S_t = {u ≥ t} with support function
h(θ, t) about the centre, h(·, 0) = 1, v = −h_t ≥ 0 nondecreasing in t, ρ = h + h_θθ ≥ 0,
J = ∬ v³ ρ dθ dt = ∫_D |∇u|⁻² dx. The top S_1 has zero area (a centred segment of half-length
l, or a point, after a rotation). Splitting (A): J = T1 + T2, T1 = ∬ h v³, T2 = (3/2) ∬ v² ∂_t(h_θ²).

## 1. The hull formula in closed form

For the hull B_T = conv(D × {0}, T × {1}) the speed is V(θ) = 1 − h_T(θ) for all t, and
NOTE-ARM17-SPLIT §S2 gives J(B_T) = ∫ [4V³ − 2V⁴ − (3/2) V² (1 − |y_T|²)] dθ. Since
1 − |y_T|² = 1 − h_T² − h_T'² = V(2 − V) − h_T'², this is

    J(B_T) = ∫ [ V³ − V⁴/2 + (3/2) V² (h_T')² ] dθ,          V = 1 − h_T.       (H)

The two pieces are exactly T1 and T2 of splitting (A) on the hull: T1 = ∫ V³ ∫₀¹ (1 − tV) dt =
∫ (V³ − V⁴/2), and T2 = (3/2) ∫ V² ∫₀¹ ∂_t(t² h_T'²) dt = (3/2) ∫ V² h_T'².

Closed forms (checked by hand against NOTE-ARM10-CEILING §3 and the arm-17s gates):

| body | T1 | T2 | J |
|---|---|---|---|
| cone (T = point) | π | 0 | π |
| apex at (a, 0) | π − (3π/8) a⁴ | (3π/2) a² + (3π/8) a⁴ | π (1 + 1.5 a²) |
| centred segment, half-length l | π − 4l + (8/3) l³ − (3π/8) l⁴ | (3π/2) l² − 4 l³ + (3π/8) l⁴ | π − 4l + (3π/2) l² − (4/3) l³ |
| ridge (l = 1) | 5π/8 − 4/3 = 0.6302 | 15π/8 − 4 = 1.8905 | 5π/2 − 16/3 = 2.5207 |

Reading: on a hull the whole non-radial cost sits in T2 = (3/2) ∫ V² (h_T')², the spread of the
top (h_T') weighted by the squared speed. On the ridge T2 is 75 % of J.

## 2. A per-direction floor for T1

Fix θ and write H = h_T(θ) ≥ 0. With s = 1 − h (so ds = v dt and ∫₀^{1−H} ds / v = 1):

    ∫₀¹ h v³ dt = ∫₀^{1−H} (1 − s) v(s)² ds  ≥  (27/64) (1 − H^{4/3})³,

with equality iff v ∝ (1 − s)^{−1/3}, i.e. iff h^{4/3} is linear in t. (Lagrange: 2(1 − s) v =
λ / v² gives v³ ∝ 1/(1 − s), increasing in s, so the constraint "v nondecreasing in t" is not
active; the problem is convex in 1/v.) Hence for every body with h_T ≥ 0

    T1 ≥ JF(T) := (27/64) ∫ (1 − h_T^{4/3})³ dθ.                                   (JF)

Checks: for a point top JF = 27π/32 = 2.6507, attained by the radial body h = (1 − t)^{3/4},
which is the known optimum among round bodies (LOWER-BOUND.md); for the ridge JF ≈ 0.58 against
T1 = 0.6302 (prediction D1 of arm 17s). JF is not a floor for J: T2 is sign-indefinite in
general, and on the ridge it carries 1.89 of the 2.52. A floor past the Hoelder ceiling must
bound T2 from below across directions.

## 3. Lemma W: time-warped segment hulls

Let T be the centred segment of half-length l ∈ (0, 1], V = 1 − l|cos θ|, and consider the
time-warped hulls S_t = (1 − s(t)) D + s(t) T with s: [0, 1] → [0, 1] nondecreasing, s(0) = 0,
s(1) = 1. Then h = 1 − sV, v = s'V, ρ = (1 − s) + s ρ_T with ρ_T = 2l (δ_{π/2} + δ_{−π/2}), the
body is admissible iff s is convex (h concave in t), and

    J[s] = ∫₀¹ s'(t)³ g(s(t)) dt,   g(σ) = I₁ + (4l − I₁) σ,   I₁ = ∫ V³ dθ = 2π − 12l + 3πl² − (8/3) l³.

(The σ-coefficient is ∫ V³ ρ_T dθ = 4l because V = 1 at θ = ±π/2.) Let M(l) be the mean of
u^{1/3} over the interval between 4l and I₁:

    M(l) = (3/4) ((4l)^{4/3} − I₁^{4/3}) / (4l − I₁).

**Lemma W.** (i) For every nondecreasing warp s, J[s] ≥ M(l)³, with equality iff s' g(s)^{1/3}
is constant. (ii) If 4l ≤ I₁(l), i.e. l ≤ l* = 0.53651…, the equality warp is convex, so the
minimum over admissible warps is M(l)³ ≤ J(B_l), strictly below it for l < l*. (iii) If
4l ≥ I₁(l), the plain hull s(t) = t is optimal among convex warps: J[s] ≥ J(B_l) = (I₁ + 4l)/2.
(iv) Over all l ∈ [0, 1] and all convex warps the minimum is the plain hull at
l_h = (3π − √(9π² − 64))/8 = 0.555271, J = 2.145185 (the LWZ/Plakhov segment hull, arXiv:2009.12128).

Proof. (i) Put G(σ) = ∫₀^σ g^{1/3} and σ(t) = G(s(t)); then σ' = g(s)^{1/3} s' and
J[s] = ∫ σ'³ ≥ (∫ σ')³ = G(1)³ = M(l)³ by Jensen, equality iff σ' is constant. (ii) Solving
σ' = const gives (I₁ + (4l − I₁) s)^{4/3} linear in t, i.e. s(t) = [(I₁^{4/3} + t((4l)^{4/3} −
I₁^{4/3}))^{3/4} − I₁] / (4l − I₁), and s' = C (g(s))^{−1/3} with C = M(l): s' increases iff g
decreases along the path iff 4l < I₁. Strictness: u ↦ u^{1/3} is strictly concave, so M(l)³ <
(I₁ + 4l)/2 unless 4l = I₁. (iii) For convex s, ∫ s'³ ≥ 1 (Jensen) and ∫ s'³ s dt ≥ 1/2: with
p(σ) the speed s' as a function of position σ = s, ∫ s'³ s dt = ∫₀¹ p(σ)² σ dσ ≥ ∫ p² · ∫ σ =
(1/2) ∫ p² (Chebyshev, p² and σ both nondecreasing) ≥ (1/2)(∫ p)² (Jensen) ≥ 1/2 (AM–HM:
∫ p ≥ 1/∫ (1/p) and ∫ (1/p) dσ = ∫ dt ≤ 1). Both coefficients I₁ and 4l − I₁ are ≥ 0, so
J[s] ≥ I₁ + (4l − I₁)/2 = J(B_l). (iv) l_h > l*, so on [l*, 1] the minimum is J(B_{l_h}); on
[0, l*] the warp optimum M(l)³ stays near or above J(B_{l*}) = 2.146074 by a margin that the closed form
tabulates (arm 18a, gate G5; by hand J*(0.5) = 2.151823, J*(0.52) = 2.14804, both above
2.145185). ∎

At l = 0 the lemma returns the radial optimum 27π/32, as it should.

What it means: making every direction accelerate in the same way cannot beat the hull, and
the record body (2.139803, which beats the hull over its own top, 2.149477, by 0.009674) owes
its advantage to direction-dependent speed profiles. Arm 18a measures them: the acceleration
term AC of splitting (C), the per-direction index v(θ,1⁻)/v(θ,0⁺), and which sectors of
direction save relative to the hull.

## 4. Conjecture C-T2 (a testable floor route)

For every admissible body with centred segment top of half-length l:  T2 ≥ T2_hull(l) =
(3π/2) l² − 4l³ + (3π/8) l⁴. If true, (JF) would give J ≥ min_l [JF(l) + T2_hull(l)], which by
hand is about 1.9 at l ≈ 0.55 (a jump from 1.483 toward 2). The per-direction relaxations of
NOTE-ARM17-SPLIT §S3 do not disprove it (they relax |x|², not h_θ² with its coupling to v
through v_θ = −h_θt), and they do not prove it either. The record body is the first test
(prediction D3 of arm 18a): T2_rec against 0.784471. A violation kills the conjecture as stated;
a pass makes a proof attempt worth a run. Dead-end register: uniform time warps (Lemma W) add
nothing on the upper-bound side.

## 5. Prior work

Searched 2026-12-08: arXiv:2009.12128 (LWZ; the infinite-height problem, the segment hull),
arXiv:1908.01042 and arXiv:2003.06682 (Plakhov; a note on convex bodies, and the nose-stretching
family at finite height, a different one-parameter family), arXiv:2511.09177 (convex hulls of
extremal arcs, finite height), arXiv:2511.01041 (survey). None states (H), (JF) or Lemma W.
The identities may well be folklore; the contribution claimed is small: the closed forms, the
sharp per-direction floor for T1, Lemma W with its threshold l*, and the conjecture.
