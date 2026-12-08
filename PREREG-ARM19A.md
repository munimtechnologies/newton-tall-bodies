# Pre-registration: arm 19a, per-direction floors tested on three exact families

MV2 of Munim, Inc. Filed 2026-12-08, before the job ran. Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; the code was desk-checked only (the run that wrote
it had no shell) and no human expert has checked any of it. Derivations: NOTE-ARM19-PERDIRECTION.md.
Code: arm19a.py, test_arm19a.py (numpy 2.1.3, scipy 1.14.1). Job: compete `newton-arm19a-v1`
(1 CPU, 1 GB). Nothing here changes the proved floor 1.459 or the certified record 2.13980345235297630.

## What it measures

1. **Two-schedule bodies** S_t = (1 − p(t)) D + b(t)·[−e, e] (p convex, p″ ≥ b″, b′ ≤ p′, b ≥ 0),
   with J and T2 in closed form. M1: minimum of J over piecewise-linear schedules (N = 40 steps;
   every schedule found is a real body, so any value found is a true upper bound). M3: minimum of J
   at fixed top half-length l ∈ {0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8}.
2. **Power family** h = (1 − t + t (l|cos θ|)^q)^{1/q}, 1 ≤ q < 3/2 (q = 1 is the segment hull,
   q = 4/3 has T1 = JF(l) exactly). M2: J on the grid q ∈ {1, 1.025, 1.05, 1.1, …, 4/3, 1.35, 1.4}
   × l ∈ {0.30, 0.31, …, 0.80}, and D(l) = dJ/dq at q = 1.
3. **Ruffled radial bodies** h = (1 − t)^{3/4}(1 + ε t cos kθ). M5: J at the largest admissible ε
   for k = 2…6.
4. M4: the C-J right-hand side JF(l) + T2_hull(l) on l ∈ [0, 1] (step 0.005), its minimum and where.

## Gates (a gate that did not run is a failed gate)

- G1: J and T2 of examples E1, E2, E3 equal their closed forms to 1e-12 and the bodies pass the
  admissibility checks; the polynomial evaluator reproduces the hull at l = 0.3, 0.555271, 0.8.
- G2: the piecewise evaluator reproduces the hull exactly, converges to E1 (error < 1e-5 at
  N = 1600, decreasing), and its analytic gradient matches central differences to 1e-6.
- G3: quadrature J of the ruffled bodies equals the closed form 27π/32 + ε²π(117/192 − (9/64)(k² −
  1)) + ε⁴(3π/4)(1 − k²)/40 to 1e-9 at five (k, ε); ε = 1/8, k = 3 is admissible and ε = 0.13 is not.
- G4: power family at q = 1 equals the hull (J and T2, 1e-9); at q = 4/3, T1 = JF(l) (1e-9); for
  q ∈ {1.1, 4/3, 1.4} and l ∈ {0.3, 0.5, 0.7} the two routes (T1 + T2 versus ∬ v³ρ with the closed-form ρ)
  agree to 1e-7, the step-halved quadrature agrees to 1e-9, and ρ ≥ 0 and h_tt ≤ 0 on a grid.
- G5: a one-sided finite difference of J in q at q = 1 matches the formula D(l) to 1e-4 at
  l = 0.2, 0.555271, 0.8.
- G6 (Lemma U): with p(t) = t fixed, the optimiser returns the hull at l_h: |J − 2.145185| < 1e-6,
  |l − 0.555271| < 1e-3.

## Predictions (made before any output exists)

- D1: all gates pass.
- D2: the two-schedule family does not beat the segment hull by more than 1e-4
  (min J ≥ 2.145185 − 1e-4). Confidence about 60%: Lemma W (p = b/l) and Lemma U (p = t) both
  return the hull, but the joint family is larger.
- D3: in the power family the smallest J on the grid is at q = 1 (the hull), and
  D(l_h) ∈ [0.035, 0.048] (hand value 0.0415).
- D4: min over l of JF(l) + T2_hull(l) lies in [2.05, 2.09] at l ∈ [0.45, 0.60] (hand value
  2.068 at l ≈ 0.52; this corrects the "about 1.9" in NOTE-ARM18-WARP §4).
- D5: J − JF(l) − T2_hull(l) ≥ 0 at every l in M3 for the best two-schedule body and the best
  power-family body (no violation of C-J inside these two families; the l = 0 ruffle is a
  violation already proved by hand and is excluded here).
- D6: among k = 2…6 with η = x^{3/4}(1 − x), the lowest ruffle is k = 3 at ε = 1/8 with
  J = 2.625293 (±1e-5).

## Reading the outcome

- D2 failing would be a real upper-bound result: a two-schedule body below the classical hull
  2.145185 (still far from the record 2.1398 unless it is very low); it would be certified before
  any claim.
- D5 failing kills C-J inside a simple family at moderate l; D5 holding leaves C-J's floor (≈ 2.07)
  open as a global statement, but C-J is already false per-l at l = 0 (NOTE-ARM19 §5), so any proof
  attempt has to target the global form min over l, not each l.
- A gate failure caused by the desk code is reported as such, fixed only in a -v2 job, and the
  predictions are graded on the -v2 output.
