# Pre-registration: arm 18a, anatomy of the record body under the splittings (A) and (C)

MV2 of Munim, Inc. Filed 2026-12-08, before the job ran. Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; no human expert has checked it.

## Question

NOTE-ARM17-SPLIT.md splits the resistance of any admissible body as

- (A) J = T1 + T2 with T1 = ∬ h v³ dθ dt and T2 = (3/2) ∬ v² ∂_t(h_θ²) dθ dt, and
- (C) J = HP + AC with HP = 4 T1 − (3/2) ∫ v₁² (1 − |x₁|²) dθ (the hull part, exact on hulls) and
  AC = 3 ∬ (1 − |x|²) v v_t ≥ 0 (the acceleration term, zero on hulls).

NOTE-ARM18-WARP.md adds the per-direction Jensen floor T1 ≥ JF := (27/64) ∫ (1 − h_T^{4/3})³ dθ and
Lemma W (no time-warp of a segment hull beats the plain hull; the record body's advantage over
hulls must come from direction-dependent speed profiles).

This arm measures, on the certified record body (J = 2.13980345235297630, GRADE-RUN8.md,
conv of the unit disk and 150 D₂-images of results3/newton-lz-v1/runs/lz-free-s0.json), the
quantities T1, T2, JF, HP, the top term and AC, the per-direction acceleration index
a(θ) = v(θ,1⁻)/v(θ,0⁺), and the split of J by sectors of direction, each side by side with the
plain hull B_l over the record's own top segment (half-length l_rec = 0.514190). It also checks
Lemma W numerically.

The point for the floor programme: a floor past the Hoelder ceiling (~1.483) must charge the
term T2 across directions. Conjecture C-T2 (NOTE-ARM18-WARP §4) says T2 ≥ T2_hull(l) for every
body with a centred segment top of half-length l. The record is its first test (D3). One
violation kills it.

## What runs

`newton/job18a/anatomy18.py` (numpy only; compete job newton-arm18a-v1, 1 CPU, 1 GB):

1. T0: `python -m unittest -v test_anatomy18` (closed forms, D₂ images, upper hull, exact
   support functions, small-grid controls, Lemma W).
2. Downloads the record parameters from the repo, expands them under D₂ exactly as
   `gap_anatomy.py` does (gate G6: 150 images, max z = 1, top = two points (±l, 0)).
3. Controls on the grid (K, Nt) = (8192, 2000): cone, apex (0.4, 0, 1), segment hulls
   l ∈ {0.3, l_h = 0.555271, 1, l_rec}, and the optimal time warp of B_0.45.
4. Record on (8192, 2000) and (32768, 8000).
5. Lemma W table on l ∈ [0, 1] (closed forms).

Level sets are circumscribed polygons on K normals (as in arm 14); T1 and JF use the plain
dθ measure; the top term uses the terminal envelope speed v₁(θ) and the exact support point of
the top set; AC := J − HP and T2 := J − T1 by definition.

## Gates (a gate that does not run is a failed gate)

- T0: all unit tests pass.
- G1: |J_rec(32768, 8000) − 2.13980345235297630| ≤ 1e-3.
- G2: |J_fine − J_coarse| ≤ 2e-3 and |AC_fine − AC_coarse| ≤ 5e-3 on the record.
- G3: controls within tolerance of the closed forms (cone and apex 2e-3; hulls 5e-3) for J, T1,
  T2, the top term and AC = 0. Closed forms: hull T1 = π − 4l + (8/3)l³ − (3π/8)l⁴,
  T2 = (3π/2)l² − 4l³ + (3π/8)l⁴, top = −(3/2)(1 − l²)(2π − 8l + πl²); apex T1 = π − (3π/8)a⁴,
  T2 = (3π/2)a² + (3π/8)a⁴; cone T1 = π, T2 = 0, top = −3π.
- G4: optimal warp of B_0.45: |J − M(0.45)³| ≤ 5e-3 and J ≤ J(B_0.45) − 3e-3
  (M(0.45)³ = 2.16837 by hand, J(B_0.45) = 2.17435).
- G5: Lemma W table: J*(l) ≤ J(B_l) everywhere; M(l*)³ = J(B_{l*}) at l* = 0.5365 (1e-9);
  J*(l) > J(B_{l_h}) + 1e-4 for all l < l*; the grid minimum of J* sits at l_h within 1e-3 and
  equals J(B_{l_h}) = 2.145185 within 1e-5.
- G6: 150 images, max z = 1 (1e-9), top is the centred segment (±l_rec, 0).
- G7: ∫ w dt = π within 5e-4 and no negative edge length (≥ −1e-9) on the record, both grids.
- G8: AC_rec ≥ −2e-3 on both grids (the non-negativity claim of NOTE-ARM17-SPLIT §S2 on a
  polytope-plus-disk body).

## Predictions (by hand, recorded before the run; they do not gate)

- D1: 0.01 ≤ AC_rec ≤ 0.5.
- D2: T1_rec ≤ T1_hull(l_rec) − 0.01, with T1_hull(0.514190) = 1.365006.
- D3: T2_rec ≥ T2_hull(l_rec) = 0.784471 (conjecture C-T2 survives its first test; ~60 % sure).
- D4: J(B_{l_rec}) − J_rec = 0.009674 ± 0.001, and more than half of that saving comes from
  directions more than 45° from the segment axis.
- D5: a(π/2) ∈ [1.2, 4], a(0) ∈ [1, 4], and at least 80 % of directions have a > 1.05
  (the record accelerates almost everywhere).
- D6: JF(l_rec) ∈ [1.08, 1.26] and T1_rec − JF ≥ 0.05.
- D7: AC > 1e-3 for the optimal warp of B_0.45.

## Outcomes

- "anatomy confirmed": T0 and G1–G8 pass. Grade as GRADE-ARM18A.md with the D-table; the
  infinite-height article gets a dated changelog line only if a number there changes.
- "code fault": a control gate (G3, G4, G5, G7) or G6 fails. Fix code only (never a gate or a
  prediction) in AMENDMENT-18A-1.md and re-run as -v2.
- "identity broken": G8 fails with G3 passing. That would mean the acceleration term is not
  non-negative on polytope bodies; NOTE-ARM17-SPLIT §S2 would be withdrawn for non-smooth bodies.
- D3 failing is a real result either way: it kills conjecture C-T2 as stated.

## Prior work

Searches on 2026-12-08 (arXiv, Google Scholar: "Newton minimal resistance infinite height",
"nose stretching", "hull segment time warp") found no published decomposition of this kind and
no bound on T2. Closest: Lokutsievskiy–Wachsmuth–Zelikin, arXiv:2009.12128 (the infinite-height
problem and the segment hull); Plakhov, arXiv:2003.06682 (nose stretching, finite height);
arXiv:2511.09177 (convex hulls of extremal arcs, finite height).
