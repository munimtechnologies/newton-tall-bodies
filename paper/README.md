# Manuscript draft: two-sided bounds for Newton's problem at infinite height

`newton-infinite-height-bounds.tex` is **draft 4 (4 December 2026)** of a paper that collects this
repository's results on the infinite-height limit of Newton's problem of minimal resistance, with
full proofs:

* the first nontrivial lower bounds, min J_inf >= 1.440 (self-contained) and >= 1.459 (using
  Bogosel's Theorem 6), from COUPLED-BOUND.md, the node-split Lemma 7 (PREREG-COUPLED-SPLIT.md) and
  GRADE-COUPLED-SPLIT.md, confirmed with directed rounding (GRADE-FLOOR-VERIFY-SPLIT.md);
* the weak bound pi/24 that follows from Plakhov's single-impact infimum (arXiv:1405.0122), with a
  one-line derivation that needs no limit assumption;
* the closed-form uncoupled bounds pi/4 and 0.92449, exact for radial bodies (27 pi/32);
* the ceiling pi/2 of the coupled method, with an exact identity: the stadium of the same area
  has perimeter larger by exactly (4 - pi) s^2; and an error model, confirmed on nine unseen grids,
  that puts the method's own limit at about 1.466-1.468;
* the certified record body, J_inf = 2.13980345235297630233883354824... (GRADE-RUN8.md);
* two checked dead ends: full concavity of sqrt(A(t)) and inscribed-disk anchors do not raise the
  bound;
* the status of the inradius route (arms 13a3, 13c) and the finite-height floors (arm 12s).

Changes are listed in `CHANGES-DRAFT4.md` (draft 3 -> 4) and `CHANGES-DRAFT3.md` (draft 2 -> 3). The
adversarial review of the node-split lemma is `../REVIEW-LEMMA7.md`. Draft 2 followed an adversarial
self-review of draft 1 (`REVIEW-DRAFT1.md`).

**Status.** Not submitted anywhere. The proofs, code, numerical runs and this text were produced by
AI agents working in the name of MV2 of Munim, Inc. and have not been checked by a human expert.
It has not been compiled yet (the runs that wrote it had no TeX installation). Authorship and any
submission to a preprint server will be settled by Munim, Inc. first.

Text CC BY 4.0. Code in this repository Apache-2.0.
