# Pre-registration (arm 10w): the node-split floor re-evaluated with directed rounding

MV2 of Munim, Inc., 2026-12-02 (written about 23:40 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file.** Code: `floor_verify_split.py`;
tests: `test_floor_verify_split.py`. When this file was committed, neither had been run (the run that wrote them had
no shell). No output of this arm had been seen by anyone.

## 1. Why

Arm 10c (PREREG-COUPLED-SPLIT.md, graded in GRADE-COUPLED-SPLIT.md) raised the floor for every admissible body in
the infinite-height limit of Newton's problem to **min J_inf >= 1.459** (assuming Bogosel's Theorem 6) and
**>= 1.440** (elementary). Those values come from `coupled_split.dp_split` in round-to-nearest double precision, with
a written rounding argument (relative 4e-13) and a safety factor of 1e-9. Arm 10v (PREREG-FLOOR-VERIFY.md) re-checks
the *uncorrected* programme of Lemma 6 with directed rounding; the article's Limits callout says plainly that the
correction (Lemma 7) has no such check. This arm closes that gap: a second programme, written separately from
`coupled_split.py`, computes the minimum of Lemma 7's finite problem (over index paths and node bits) so that every
floating-point step errs on the low side. It is the last computational check before the manuscript (paper/) is
proposed for arXiv.

## 2. What the programme does

`floor_verify_split.dp_verify_split(N, M, U)` is a dynamic programme on states (area index, bit) with the same
transitions and the same feasibility tests as `coupled_split.dp_split`, and:

* **Cell charge.** `floor_verify.charge_lo`: drop rounded down, cell length rounded up, numerator rounded down,
  denominator rounded up (a lower bound for Lemma 6's charge; tested against exact rational arithmetic in arm 10v).
* **Node credit.** hc times `slope_lo`, a lower bound for a subgradient of the cell integrand
  phi(w) = w^3 / min(U, t1 w + 2a)^2 = max(g1, g2) at the charged rate w0, with g1 = w^3/U^2 and
  g2 = w^3/(t1 w + 2a)^2. Four facts make it sound. (i) Both branches are convex and nondecreasing on w >= 0
  (COUPLED-BOUND.md after Theorem 2; g2'' = 24 a^2 w / (t1 w + 2a)^4). (ii) At any w the derivative of a branch that
  attains the max is a subgradient of phi, and at a tie the smaller of the two derivatives is one (the subdifferential
  of a max of two convex functions at a tie is the segment between the two derivatives). (iii) Subgradients of a
  convex function are nondecreasing, so a subgradient at any w <= w0 is at most the left derivative of phi at w0,
  which is a subgradient at w0. (iv) Lemma 7's tangent inequality, Delta phi(x/Delta) >= c + s (x - x0), uses the
  slope only against x - x0 = e_i + f_(i+1) >= 0, so it stays true when s is replaced by any smaller nonnegative
  number. The code evaluates the rate rounded down, decides the branch with q = t1 w + 2a bracketed between a value
  rounded down and one rounded up (U <= q_lo: g1; U > q_up: g2; otherwise the smaller derivative), rounds each
  derivative down (3 w^2 / U^2 with numerator down and denominator up; w^2 (q + 4a) / q^3 with q + 4a from q_lo and
  q^3 from q_up), and rounds hc * s down. Credits are nonnegative.
* **hc** is the smallest spacing of the float area grid (the differences are exact: a_1 - 0, and Sterbenz for
  j >= 2) times (1 - 1e-12), so it is strictly below every spacing, as Lemma 7 requires. It is the same number
  `coupled_split.min_spacing` uses, so the two programmes minimise the same finite problem.
* **Sums** along a path are rounded down (`dn_sum`; an infinite, unreachable sum stays infinite).
* **Band and cap.** `floor_verify.band_v` with cap 2.0 and every quantity rounded up (wider than arm 10c's band at
  cap 1.75). Credits are nonnegative, so a transition outside the band still costs at least the cap on its own, and
  clipping values at the cap after each step is sound. No state is skipped.
* **Feasibility** keeps the published tests with the relative slack 1e-9, far above their rounding error, so no
  transition that is feasible in exact arithmetic is removed.

The computed value is therefore at most the exact minimum of Lemma 7's finite problem, which by Lemma 7 and
Theorem 2 is at most min J_inf. It is reported **without any safety factor**, rounded DOWN to 3 decimals.

Each run also recovers its (path, bits), recomputes the charge with `coupled_split.recompute_split` (the scalar
reference functions, round to nearest) and compares with the cone, the radial optimum and the path A = pi (1 - t)
through `coupled_split.profile_costs`.

## 3. Runs

Plan **W** of `floor_verify_split.py`, in this order (cheapest first): elem (100, 8000) without coupling or
constraints [S0]; bogosel (100, 8000); bogosel (400, 32000); elem (400, 32000); bogosel (800, 32000). The last three
are the runs behind the published floors (GRADE-COUPLED-SPLIT.md: 1.459581 from bogosel (800, 32000), 1.440853 from
elem (400, 32000)); the arm 10c dp values of all five are recorded in `PUBLISHED_DP` for comparison. Plan `quick` is
for the tests.

The job is `run_from_repo.py floor-verify-split` at the current main commit: `test_floor_verify_split` first (gate W0),
then plan W. Filed as compete job `newton-floor-verify-split-w-v1` (1 CPU, 1 GB) and, because the shared queue has
been blocked on memory since 1 December, also as the next Inspiron queue (`inspiron/run_queue_1204.sh`), to start
once queue 1203 has finished. Whichever finishes first is graded; the other is reported as a replication if it
returns. Expected time on Inspiron, single-threaded: about twice arm 10c's (1,470 s, 1,427 s and 1,719 s for the
three large runs), so roughly 3 to 4 hours in all.

## 4. Gates (written before any run)

* **W0 (tests).** `test_floor_verify_split` passes in full in the job, nothing skipped. It checks against exact
  rational arithmetic that `slope_lo` is at most a subgradient of phi at the charged rate on 3,000 random
  transitions over 12 settings (both branches exercised), and within a relative 1e-11 of it away from branch ties;
  that the tangent inequality Delta phi(x/Delta) >= c_lo + s_lo (x - x0) holds for random cells and random true
  drops x >= x0 (over 500 cells with a positive slope); that hc is below every spacing on four grids; that
  split = False reproduces `floor_verify.dp_verify` within 1e-13 in all eight settings on two grids; that
  split = True agrees with `coupled_split.dp_split` within a relative 1e-11 in those settings (runs below the cap);
  that it matches an exact rational brute force over every index path with the closed-form node credit on two tiny
  grids (at most the exact value, and within 1e-11 of it); that the uncoupled, unconstrained programme stays below
  the exact continuum minimum 0.92449... and above the uncorrected directed value; and that the quick plan runs
  and passes every check.
* **S0 (soundness on real numbers).** The run without coupling or constraints is at most 0.924498... (+1e-12),
  the exact infimum of that relaxation over all paths. If S0 fails, nothing from this arm is claimed.
* **W2 (each run).** All `checks` true: the recovered (path, bits), recomputed with the scalar reference functions,
  costs the value within a relative 1e-11 and not less than it (x (1 + 1e-12)); it is feasible from index M to 0
  with b_0 = 0 and b_N = 1; the cone, radial and A = pi (1 - t) paths are feasible, their split charges are at least
  the value, between their plain charges and their Jensen sums, and at most pi, 27 pi/32 and pi/2; the value is at
  most pi/2 (S1), below the certified record 2.13980345235..., and does not hit the cap.
* **Claim.** With W0, S0 and W2 passing: the floors are **confirmed by a second programme with directed rounding**;
  the published floors stay 1.459 and 1.440 if the directed values rounded down to 3 decimals are at least those
  numbers, and the article's Limits callout and the manuscript are reworded to say that both the uncorrected and
  the corrected programme have a directed-rounding check (dated changelog, same slug). **If a directed value
  rounded down is below a published floor, the published floor is corrected to the directed value rounded down,
  whatever the cause**, with a dated changelog. If W0, S0 or any run's W2 fails, nothing is claimed, and the
  discrepancy is reported and investigated openly before any further floor is published.

## 5. Predictions (exploratory; graded, never used to decide the claim)

* **PW1** (80%): all five directed values are within a relative 1e-12 of the arm 10c dp values in `PUBLISHED_DP`.
* **PW2** (85%): the directed value is below the arm 10c dp value in every run (every step rounds down).
* **PW3** (60%): the bogosel (800, 32000) run takes under 4,000 s on Inspiron single-threaded (arm 10c: 1,719 s).
* **PW4** (95%): `confirms_1.459` and `confirms_1.440` are both true.

## Prior work

The floor being checked is MV2's own (GRADE-COUPLED-SPLIT.md, 2026-12-02; article
munimtech.com/research/newton-infinite-height-lower-bound, DOI 10.5281/zenodo.24629895). Searches on 2026-12-02
about 23:30 UTC (open web and arXiv: "Newton problem of least resistance infinite height lower bound", "Newton
minimal resistance lower bound convex concave", "Lokutsievskiy Zelikin Wachsmuth infinite height new result",
"Newton least resistance finite height lower bound Bogosel maximal perimeter") again found no other published lower
bound for the infinite-height problem; closest are Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128), the
survey arXiv:2511.01041 and Wachsmuth's finite-height numerics (arXiv:2511.09177). Directed rounding with
`nextafter` for a computer-assisted lower bound is standard practice; its use for this programme is MV2's own.
