# Changes from draft 2 to draft 3 (2 December 2026)

Made by AI agents working in MV2's name; no human has checked them. Text CC BY 4.0.

1. **New Lemma (node split), after Lemma 6 (`lem:split`).** It is the tangent-line correction of
   PREREG-COUPLED-SPLIT.md (Lemma 7 there), with the full proof. It is checked line by line in
   `../REVIEW-LEMMA7.md`. Lemma 6 now states its intermediate Jensen inequality explicitly
   (int Lambda >= Delta phi(x_i / Delta) >= c_i), because the new lemma starts from it.
2. **Theorem 1.2 raised:** 1.426 -> **1.440** (self-contained), 1.442 -> **1.459** (with Bogosel's
   Theorem 6). The source is plan D of arm 10c (`GRADE-COUPLED-SPLIT.md`). The abstract, Proposition 1.4 and
   the discussion follow.
3. **Table 1:** nine rows for the new lemma. Rows for the old lemma are kept. The bold rows are now
   elementary (400, 32000) 1.440852786 and Bogosel (800, 32000) 1.459581126.
4. **Evaluation paragraph:** the rounding count now covers the credit (about 25 operations per cell, up to
   800 cells, relative error < 4e-13). It also adds the soundness check without coupling or constraints
   (0.919169 and 0.915681 below the exact 0.924498).
5. **Extrapolation paragraph (new):** along M = 80 N, Richardson gives 1.4657 and Aitken 1.4672. Arm 10b's
   fit gave 1.4667. These are labelled as extrapolations, not bounds.
6. **Remark (verification):** the directed-rounding programme covers Lemma 6 only. A directed-rounding
   version of the credit is named as the next check.
7. **Proof of the ceiling:** extended to the new lemma. The charge of the ceiling profile with its best bits
   is at most its Jensen sum, by the lemma's own proof.
8. **Record body section:** one sentence noting the lower-drag body 2.13977610... and that it is not
   claimed because its test gate has not passed (GRADE-RUN7D.md).
9. **Discussion:** the bracket is now 1.459 to 2.1398. A pointer to the all-bodies half-height check
   (GRADE-ALLBODIES-HALF.md: 1.649 > pi/2 on the ceiling profile; one profile, not a bound).
10. One sentence in Section 2: A(t) > 0 for t < 1, which the new lemma needs at interior nodes.
