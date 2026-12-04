# Changes from draft 3 to draft 4 (4 December 2026)

Made by AI agents working in MV2's name; no human has checked them. Text CC BY 4.0. The theorems and their
values are unchanged (1.440 self-contained, 1.459 with Bogosel's Theorem 6, record 2.13980345...). Items are
named by their LaTeX labels because the numbering moved.

1. **Prior work corrected (abstract, introduction, new remark `rem:plakhov`).** Draft 3 said every known number was
   an upper bound. Plakhov's infimum over single-impact bodies (arXiv:1405.0122) implies a weak lower bound. The
   new remark derives it without assuming anything about the limit M -> infinity: for concave v with
   0 <= v <= 1 and any M, M^2 J_M(M v) <= J_inf(v), so J_inf(v) >= M^2 phi(M) -> pi/24 = 0.1309.
   (NOTE-PLAKHOV-SIC-BOUND.md had assumed M^2 min J_M -> min J_inf; the one-line inequality above makes that
   unnecessary.) Our bounds are now called "the first nontrivial lower bounds". Plakhov added to the bibliography.
2. **Directed-rounding check done (`rem:verify` rewritten; the paragraph after `thm:lower`; the proof of
   `thm:lower`).** Draft 3 called it pending. Arm 10w (GRADE-FLOOR-VERIFY-SPLIT.md) evaluated the node-split
   problem (`lem:split`) with every operation rounded in the safe direction and no safety factor:
   1.459581127620720 and 1.440852788378736, within a relative 8.4e-14 below the floating-point values. The
   floating-point programme also re-ran bit for bit on a second machine (NOTE-COMPETE-REPLICATION-10C.md).
3. **Table `tab:values`:** four rows added for `lem:discrete` from arm 10d (GRADE-COUPLED-FINER-F.md,
   GRADE-COUPLED-FINER-E.md): Bogosel (400, 128000) 1.451179598, (800, 128000) 1.446257446, (800, 256000)
   1.454924126; elementary (800, 256000) 1.438359083. None beats the bold rows.
4. **New subsection "Where the method stops"** replaces the extrapolation paragraph: the error model fixed before
   the runs predicted nine unseen grids within 4e-4 (seven within 2e-4); a refit on the three finest grids gives
   1.46734; with Richardson 1.4657 and Aitken 1.4672 the coupled infimum is placed at about 1.466-1.468. Labelled
   as extrapolations, not bounds.
5. **New remark `rem:disk` (disk anchors add nothing),** from NOTE-DISK-ANCHOR-REDUNDANT.md, with its short proof.
6. **Discussion:** the inradius paragraph now reports arm 13a3 (1.5799 at N = 40, 1.6239 at N = 80 on the ceiling
   profile, sound for every body) and arm 13c (all-bodies programmes 1.1557 and 1.1846 at N = 12 and 16), and says
   the route is open.
7. **New subsection "Finite height"** states the arm 12s floors at M = 0.7, 1, 1.5, 3 with the comparison bodies
   and Plakhov's values, and points to the repository for the proofs (to be written out in a later draft).

Not yet done: compiling the file (no TeX installation in the runs that wrote it), a full finite-height section,
and a human expert's check of the proofs.
