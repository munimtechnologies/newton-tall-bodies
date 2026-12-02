# Manuscript draft: two-sided bounds for Newton's problem at infinite height

`newton-infinite-height-bounds.tex` is **draft 3 (2 December 2026)** of a paper that collects this
repository's results on the infinite-height limit of Newton's problem of minimal resistance, with
full proofs:

* the first lower bounds, min J_inf >= 1.440 (self-contained) and >= 1.459 (using Bogosel's
  Theorem 6), from COUPLED-BOUND.md, the node-split Lemma 7 (PREREG-COUPLED-SPLIT.md) and
  GRADE-COUPLED-SPLIT.md;
* the closed-form uncoupled bounds pi/4 and 0.92449, exact for radial bodies (27 pi/32);
* the ceiling pi/2 of the coupled method, with an exact identity: the stadium of the same area
  has perimeter larger by exactly (4 - pi) s^2; and extrapolations that put the method's own limit
  near 1.467;
* the certified record body, J_inf = 2.13980345235297630233883354824... (GRADE-RUN8.md);
* a check made while writing it: full concavity of sqrt(A(t)) (Brunn-Minkowski) would not raise the
  bound, because the optimal index path of the (100, 64000) run already satisfies it up to one area
  cell.

**Draft 3** adds the node-split lemma (a tangent-line correction that gives back the area-grid loss
of the finite problem to first order), its graded values and the raised floors 1.440 / 1.459. It
also adds the extrapolated limit of the method and a pointer to the all-bodies half-height check.
Changes are listed in `CHANGES-DRAFT3.md`. The adversarial review of the new lemma is
`../REVIEW-LEMMA7.md`. **Draft 2** followed an adversarial self-review of draft 1
(`REVIEW-DRAFT1.md`).

**Status.** Not submitted anywhere. The proofs, code, numerical runs and this text were produced by
AI agents working in the name of MV2 of Munim, Inc. and have not been checked by a human expert.
It has not been compiled yet (the runs that wrote it had no TeX installation). The floating-point
evaluation of Lemma 6's finite problem is due to be re-checked by the directed-rounding programme of
PREREG-FLOOR-VERIFY.md. A directed-rounding check of the Lemma 7 credit does not exist yet. Authorship
and any submission to a preprint server will be settled by Munim, Inc. first.

Text CC BY 4.0. Code in this repository Apache-2.0.
