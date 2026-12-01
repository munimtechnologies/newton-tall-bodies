# Pre-registration: the all-bodies cost of the ceiling path (Lemma H check)

MV2 of Munim, Inc., committed 2026-12-01 before any run of `check_allbodies_half.py` or `test_allbodies_half.py`.
Written by AI agents working in MV2's name; no human has checked it. Text CC BY 4.0, code Apache-2.0.
Note: NOTE-ALLBODIES-HALF.md.

## What is computed

C_H = int_0^(1/2) C_t dt + pi/3: the per-height inradius cost of NOTE-ARM11-INRADIUS.md on the ceiling path
(A = pi(1 - t), P = pi(2 - t), w = pi, rho = 1 - t), kept only below half height, where Lemma H makes it valid for
every body, plus the Hoelder cost above. The integral uses midpoint quadrature with n = 100, 200 and 400 points per
half, and Simpson with 1000 cells inside each level (the quadrature of `check_inradius_note.py`). It is a diagnostic
of the method with the perimeter known, not a floor.

## Gates (they must pass for the numbers to be used)

- H0: every test in `test_allbodies_half.py` passes (Lemma H on 300 random concave bodies, split = unsplit
  quadrature, Hoelder halves within the proved midpoint error, C_t >= Hoelder at sample levels).
- H1: the lower-half integral at n = 200 and n = 400 agrees to a relative 1e-5.
- H2: the C0 total (both halves at n = 400, the same 800 midpoints as before) reproduces GRADE-INRADIUS.md's
  1.6727101117644307 to a relative 1e-5.

## Predictions (made from the seven machine levels in results-inradius, by the trapezoid rule)

- PH1 (70 %): C_H at n = 400 lies in [1.640, 1.657]. Point guess 1.649.
- PH2 (85 %): the inradius gain below 1/2, int_0^(1/2) C_t dt - pi/6, is at least 0.07.
- PH3 (99 %): C_H > pi/2.
- PH4 (70 %): the share of the total gain that lies below 1/2 is in [0.70, 0.85]. Point guess 0.77.

## What each outcome means

- PH3 holds: a programme in the Theorem H form (sound for every body) is not capped at pi/2 by the ceiling path.
  Arm 13c and later floors switch to the Theorem H form, and the C0 restriction is no longer needed.
- PH3 fails: either a bug (then gate H2 would likely fail too) or the gain sits above 1/2. Then the top-point
  inradius for t > 1/2 (NOTE-ALLBODIES-HALF.md, Section 5) becomes the next question before any all-bodies floor.
- Either way, the result is reported in GRADE-ALLBODIES-HALF.md with every number copied from the output.
