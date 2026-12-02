# Manuscript draft: two-sided bounds for Newton's problem at infinite height

`newton-infinite-height-bounds.tex` is **draft 2 (2 December 2026)** of a paper that collects this
repository's results on the infinite-height limit of Newton's problem of minimal resistance, with
full proofs:

* the first lower bounds, min J_inf >= 1.426 (self-contained) and >= 1.442 (using Bogosel's
  Theorem 6), from COUPLED-BOUND.md and GRADE-COUPLED-FINE-B.md;
* the closed-form uncoupled bounds pi/4 and 0.92449, exact for radial bodies (27 pi/32);
* the ceiling pi/2 of the coupled method, with an exact identity: the stadium of the same area
  has perimeter larger by exactly (4 - pi) s^2;
* the certified record body, J_inf = 2.13980345235297630233883354824... (GRADE-RUN8.md);
* a check made while writing it: full concavity of sqrt(A(t)) (Brunn-Minkowski) would not raise the
  bound, because the optimal index path of the (100, 64000) run already satisfies it up to one area
  cell.

**Draft 2** follows an adversarial self-review of draft 1, recorded in `REVIEW-DRAFT1.md`. No number
changed. It adds an elementary proof that the largest perimeter P_max(a) is nondecreasing, so the
finite problem now accepts any perimeter table with U_j >= P_max(a_j), monotone or not (the
floating-point Bogosel table was never shown to be monotone); it drops an unnecessary hypothesis
from the ceiling, states the j = 0 edge case, and restricts the hull formula in the discussion to
top sets with empty interior.

**Status.** Not submitted anywhere. The proofs, code, numerical runs and this text were produced by
AI agents working in the name of MV2 of Munim, Inc. and have not been checked by a human expert.
It has not been compiled yet (the runs that wrote it had no TeX installation). The floating-point
evaluation of the finite problem is due to be re-checked by the directed-rounding programme of
PREREG-FLOOR-VERIFY.md; the draft will be revised when that grade exists. Authorship and any
submission to a preprint server will be settled by Munim, Inc. first.

Text CC BY 4.0. Code in this repository Apache-2.0.
