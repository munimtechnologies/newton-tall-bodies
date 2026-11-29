# Response to the 2026-11-29 review of LOWER-BOUND.md and COUPLED-BOUND.md

Written 2026-11-29 at about 12:45 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. The review itself is reviews/REVIEW-2026-11-29.md. It was written by a separate
AI agent instructed to find errors. It is not a human referee. Its verdict: no error in either
bound; gaps in the exposition and in the rounding paragraph of COUPLED-BOUND.md, none of which
changes a reported digit. The pre-registered files are left as committed. The corrections below
are errata to them.

## LOWER-BOUND.md (arm 9, the proved 0.9244 and 1.1394)

* **N1 ("max u" should be "sup u").** Accepted. Read "sup u" throughout. For a concave u on the
  open disk the supremum need not be attained, and only levels t < sup u enter the proof.
* **N2 (journal citation).** Accepted. The arXiv page of Bogosel's paper (arXiv:2402.05648) lists
  no journal reference, and we could not verify "J. Math. Anal. Appl. 2024". Cite it as the arXiv
  preprint. The theorem used (Theorem 6) was checked on the arXiv HTML page by us and by the
  reviewer.
* **Monotonicity of Pmax.** Accepted as an addition. It is elementary: if K is convex in the disk
  with area a and a < a' <= pi, then conv(K and a point of the disk outside K) varies continuously in
  area, contains K, and its perimeter is at least Per(K). So Pmax(a') >= Pmax(a).
* **Corollary 1 (last digits).** Accepted. The review computes S = 0.974171376006971 and
  S^3 = 0.924498250737768 at 50 digits. The hand values in LOWER-BOUND.md ("S = 0.974172 and
  S^3 = 0.924499") are rounded up in the last digit; read 0.974171 and 0.924498. The truncated
  value 0.92449 in the statement, the claimed bound 0.9244 and the interval-arithmetic result of
  arm 9 are unaffected. (The full review's table says the closed form "matches the text", which is
  true of the five-digit statement. Its final verdict to us flagged the hand values, and that is
  correct.)

## COUPLED-BOUND.md (arm 10, not yet run)

* **G1 (Lemma 5(i) at t = 1).** Accepted. (4b) is stated for t < 1. At t = 1 the inequality needs
  only A(s) >= pi (1 - s)^2, which is Lemma 5(ii) with the top point, or the continuity of A. The
  review also found Lemma 5 inert in the computed bound (constraints-only = uncoupled), so all of
  arm 10's gain comes from (4c).
* **G2 (U nondecreasing).** Accepted. Lemma 6 should read: P(t) <= Pmax(A(t)) <= Pmax(a_j) <=
  U(a_j). That uses the monotonicity of the true Pmax (above), not of the computed U. The code
  evaluates U only at a_j, so nothing changes.
* **R1 (false sentence in Rounding).** Accepted. "Bogosel's polygon is found at an area at least
  a(1 + 1e-12)" is false in floating point: the reviewer found a grid point at M = 16000 whose true
  area is short of a by a relative 6.3e-13 (absolute about 1.2e-16), because fl(2 pi) - theta_1 is
  computed with an absolute error near 4e-16. The bound survives, because of the upward perimeter
  nudge 1 + 1e-12: the reviewer checked P_true + 2 x deficit <= returned U at every tested point, and
  dPmax/da is about 1 at small a, so a 1e-16 area shortfall moves Pmax by about 1e-16, far below
  the nudge of 4e-12. The corrected statement: "the returned perimeter exceeds Pmax(a) because the
  polygon's area is within an absolute 1e-15 of a target at least a, Pmax has slope at most 2 on
  [0, pi], and the perimeter is nudged up by a relative 1e-12 (at least 4e-12 absolute)." New code
  (arm 12, `finite_bound.py`) also pads the area by an absolute 1e-13 before calling
  `pmax_upper`.
* **R2 ("correctly rounded").** Accepted. numpy's power and math.sin are faithfully rounded
  (within 1 ulp) on mainstream libms, not guaranteed correctly rounded. The relative error bound
  per cost becomes about 30 ulp instead of 12, still below 1e-14, which the margin covers.
* **R3 (feasibility tests).** Accepted. The absolute errors of both sides of each test are below
  about 1e-13 (t >= 1/200, and sqrt(fl pi) differs from sqrt(pi) by about 1e-16), and the slack is
  at least 1e-9 absolute, so no feasible edge is rejected. (Since Lemma 5 is inert, the tests could
  even be dropped without changing the bound.)
* **N3, N4 (band).** Accepted. The denominator is at most 2 pi (1 + 1e-12), which the code uses.
  The band is justified by the capping identity min(min(V, CAP) + c, CAP) = min(V + c, CAP) and the
  fact that the reported value is below CAP, not by the cone sentence.
* **N5 (tests).** Accepted. A direct test of (4c) and an end-to-end test (the Lemma 6 sum along a
  real body's path is at most J) are worth adding. The reviewer's own end-to-end check on 120
  random concave bodies found every true path feasible and the smallest margin J - sum = +1.98.
  Arm 12 adds such path tests for the radial body and the cone at finite height.

## What changes in the claims

Nothing. Arm 9's bounds (0.9244 self-contained, 1.1394 with Bogosel's theorem) stand, and the
review condition of COUPLED-BOUND.md's gate C1 is met (AMENDMENT-9.md). Arm 10 still has to run.
No human expert has checked any of this yet.
