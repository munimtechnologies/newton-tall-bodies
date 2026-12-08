# Pre-registration: arm 17s, numerical check of the splittings (A), (B), (C)

MV2 of Munim, Inc. Text CC BY 4.0, code Apache-2.0. Written 2026-12-08 by AI agents working in MV2's name, before
`split_identity.py` or `test_split_identity.py` was ever run (no shell was available; both are desk-checked only).
No human expert has checked this. Reasoning: NOTE-ARM17-SPLIT.md.

## What runs

Compete job `newton-arm17s-v1`: `python -m unittest -v test_split_identity` then
`python split_identity.py --out /out/results-arm17s` (numpy 2.1.3, python 3.12, 1 CPU). Output:
`split_identity_results.json` and stdout lines BODY / HULL / OFFSETCONE / RIDGE / CHECK / SUMMARY.

Bodies (all real convex bodies: S_t = a(t) D + sum b_i(t) T_i with b_i(0) = 0, b_i', b_i'' >= 0, sum b_i <= 1,
T_i inside D): centred cone; cone with apex (0.3, 0); hull over an ellipse; the same ellipse with time warp t^2;
two tops (ellipse with 0.5 t^2, point with 0.5 t^3); disk with 0.6 t plus a thin ellipse with 0.4 t^3.
4096 directions (spectral derivatives), 48 Gauss-Legendre heights (exact for these polynomial-in-t integrands).

## Gates (a gate that does not run is a failed gate)

* T0: every unit test passes.
* S1: all six bodies pass `check_valid`.
* S2: (A), (B) and (C) each equal the direct J within relative 1e-9 on all six bodies.
* S3: the acceleration integrand 3 (1 - |x|^2) v v_t is >= -1e-12 everywhere.
* S4: the acceleration term is below 1e-10 in absolute value on the three hull bodies.
* S5: the acceleration term exceeds 1e-6 on the three time-warped bodies.
* S6: the hull formula of NOTE-ARM17-SPLIT S2 matches pi - 4l + 1.5 pi l^2 - (4/3) l^3 within 1e-12 for
  l = 0, 0.3, 0.5553, pi/4, 0.9, 1.
* S7: ridge J = 5 pi/2 - 16/3 and first term of (A) = 5 pi/8 - 4/3, both within 1e-12.
* S8: offset cones a = 0, 0.3, 0.6: direct J and (C) equal pi (1 + 1.5 a^2) within relative 1e-9.

## Outcomes

* **confirmed**: T0 and S1-S8 pass. The splittings are then checked numerically on smooth non-hull bodies and the
  hull formula on segment tops.
* **broken**: S2 fails with S1 passing and the direct J matching the closed forms (S7, S8): the identity or its
  derivation is wrong; we say so in GRADE-ARM17S.md and withdraw NOTE-ARM17-SPLIT S1-S2.
* **code fault**: T0 fails or a closed-form gate fails while S2 passes: fix the code (never a gate) in an amendment
  and re-run as -v2.

## Predictions (by hand, recorded before the run)

* D1: on the ridge the Jensen bound of the first term of (A) is between 0.55 and 0.60.
* D2: on `warped_ellipse_t2` the first term of (A) is between 50 % and 100 % of J (for a centred point top it is
  exactly 100 %, since h_thth = 0; a small top keeps it high, unlike the ridge's 25 %).
* D3: on all three warped bodies the top term of (C) is negative and the acceleration term exceeds 1.
