# Pre-registration (arm 10b): the published all-bodies floor on finer area grids

MV2 of Munim, Inc., 2026-12-02 (written about 01:00-02:00 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file.** Code: `coupled_fine.py`;
tests: `test_coupled_fine.py`. When this file was committed, neither had been run (the run that wrote them
had no shell), and no output of any finer grid had been seen by anyone.

## 1. The question

The published floor for Newton's minimum-drag problem at infinite height, **min J_inf >= 1.417 for every
admissible body** (munimtech.com/research/newton-infinite-height-lower-bound; COUPLED-BOUND.md; results in
`results10`), is the value of a dynamic programme on a grid of N = 200 heights and M = 16,000 area cells.
The resolution study then gave 1.375776, 1.403805, 1.417909 at (N, M) = (50, 4000), (100, 8000),
(200, 16000), always with M = 80 N. Arm 10b asks how much of the gap between 1.4179 and the relaxation's own
ceiling (at most pi/2 = 1.5708, NOTE-ARM10-CEILING.md; a second path there costs about 1.515) is lost to
the **area grid**, and raises the published floor as far as a compete job allows.

## 2. Why the area grid (the hypothesis, stated before any run)

Lemma 6 of COUPLED-BOUND.md charges the cell [t_i, t_(i+1)] with the lower drop bound a_(j-1) - a_k, where
A(t_i) lies in (a_(j-1), a_j] and A(t_(i+1)) in (a_(k-1), a_k]. The same height t_(i+1) is therefore placed at
a_k as the end of one cell and at a_(k-1) as the start of the next. Along any index path the charged drops add
up to about **pi - N h** (h = pi/M) instead of pi. With M = 80 N that is a fixed 1.25 per cent of the total
drop at every resolution, so the published resolution study (M/N fixed) could not see it, and its 1/N trend
(differences 0.0280, then 0.0141) measures only the time grid.

Evidence already in the repository: the uncoupled elementary programme at (100, 8000) gave 0.886057 against
its exact continuum value 0.924498 (Corollary 1 of LOWER-BOUND.md), a loss of 4.2 per cent. Its cost is
cubic in the drop, so a 1.25 per cent shortfall of drop predicts about 3.75 per cent: most of that loss is the
area grid. In the coupled programme the cost's elasticity in the drop is 3 - 2 t w/(t w + 2A), between 1 and
3 (about 2 on the paths that matter), so we expect the published value to carry an area-grid loss of roughly
0.02-0.05, half of which comes back each time M/N doubles.

## 3. What changes and what does not

* **The theorem does not change.** Every number from this arm is the exact minimum of Lemma 6's finite
  problem for a valid grid, so every one is a lower bound on min J_inf over all admissible bodies (with the
  elementary perimeter bound Q, with no outside theorem; with Bogosel's maximal perimeter, assuming Bogosel's
  Theorem 6, arXiv:2402.05648), exactly as the published 1.417.
* **Implementation.** `dp_fast` computes the same minimum as `coupled_bound.dp`: the feasibility tests are
  the same floating-point expressions on the same doubles; the cell charge is (dt w w w)/(den den) instead of
  dt w**3/den**2; source states already at the cap are skipped (costs are nonnegative, so they cannot lead
  below the cap). Tests compare it with `coupled_bound.dp` and with the brute-force reference
  `test_coupled_bound.brute_dp` in all eight settings, and every run recomputes its own cheapest path with
  the scalar reference functions `coupled_bound.edge_cost` / `edge_feasible`.
* **Cap.** The band argument of Lemma 6 works for any cap c: a transition whose drop lower bound is at
  least d*(c) = (c (2 pi UP)^2 dt^2)^(1/3) costs at least c on its own, so leaving it out and clipping every
  value at c gives min(true minimum, c). We use c = 1.75. Every value of this programme is at most the cost of
  the index path of A = pi (1 - t), which is at most pi/2 < 1.75 (NOTE-ARM10-CEILING.md; checked again by the
  tests on two grids for both perimeter bounds), so the cap never binds; a run that hits it fails its gate.
* **Rounding (amends the "Rounding" section of COUPLED-BOUND.md for N up to 400).** Each charge uses at most
  11 correctly rounded operations on nonnegative numbers; propagating relative errors (w: 2u; w^3: 8u;
  t1 w + 2a: 4u; den^2: 9u; quotient with dt: 19u; u = 2^-53) gives a relative error below 19u = 2.2e-15
  per charge, and a path of at most 400 charges is summed with at most 400 more roundings, so the computed
  minimum is within a relative (19 + 400) u < 5e-14 of the exact minimum of the finite problem. We still
  report the computed value times (1 - 1e-9). This is a stated error bound, not interval arithmetic.

## 4. Runs (two compete jobs, cheapest first; each writes its results after every run)

| plan | runs (perimeter bound, N, M) |
| --- | --- |
| A (`newton-coupled-fine-a`) | bogosel (200, 16000) [reproduction]; bogosel (100, 32000); bogosel (200, 32000); bogosel (400, 32000); elem (200, 32000); bogosel (200, 64000) |
| B (`newton-coupled-fine-b`) | bogosel (100, 8000) [reproduction]; bogosel (100, 64000); bogosel (400, 64000); elem (200, 64000) |

Both jobs run `test_coupled_fine` and the published `test_coupled_bound` first, at the same commit, through
`run_from_repo.py` (plans `coupled-fine-A`, `coupled-fine-B`).

## 5. Gates (written before any run)

* **G0 (tests).** `test_coupled_fine` and `test_coupled_bound` pass in full in the job that produced the
  number, nothing skipped.
* **G1 (reproduction).** Plan A's bogosel (200, 16000) value equals the published 1.4179085187920013 within
  1e-10; plan B's bogosel (100, 8000) equals the published 1.403805482 within 6e-10.
* **G2 (each run).** The run's `checks` are all true: its cheapest path, recomputed with the scalar reference
  functions, costs its value within a relative 1e-12 and is feasible from index M to 0; the index paths of
  the cone, the radial optimum and A = pi (1 - t) are feasible and cost at least the value; the cone and
  radial paths cost at most pi and 27 pi/32; the value is at most pi/2 + 1e-9 (S1), below the certified record
  2.13980345235..., and does not hit the cap.
* **Claim.** With G0, G1 and G2 passing for a job, each passing run of that job is a floor. We then claim
  min J_inf >= (largest passing Bogosel value) rounded DOWN to 3 decimals, "assuming Bogosel's Theorem 6",
  and min J_inf >= (largest passing elementary value) rounded DOWN to 3 decimals, "elementary". Taking the
  largest of several valid lower bounds is itself valid, so this is not a choice made after seeing output.
  A failed gate in one job does not void the other job; a failed G0 or G1 voids its own job.
  If a claim beats 1.417, the published article is updated under the same slug with a dated changelog, and the
  repository release carries the new floor.

## 6. Predictions (exploratory; graded, never used to decide the claim)

* **PF1** (80%): bogosel (200, 32000) exceeds bogosel (200, 16000) by at least 0.005 (the area grid holds a
  measurable loss).
* **PF2** (65%): bogosel (400, 32000) exceeds bogosel (200, 16000) by between 0.003 and 0.012 (the time
  grid alone follows the published 1/N trend, about +0.007).
* **PF3** (70%): the largest passing Bogosel value over both jobs is at least 1.430.
* **PF4** (40%): the largest passing Bogosel value over both jobs is at least 1.440.
* **PF5** (55%): elementary (200, 64000) is at least 1.420 (the published elementary value is 1.402144).
* **PF6** (70%): at M = 64000, N = 200 gives at least as much as N = 100.

If PF1 fails, the area grid is not where the loss is, and the hypothesis of section 2 is wrong; that is
reported as it is.

## Prior work

The floor being refined is MV2's own (published 2026-12-01, DOI 10.5281/zenodo.24629895). Searches on
2026-12-01 about 20:00 UTC and again on 2026-12-02 about 01:30 UTC found no other published lower bound for
the infinite-height Newton problem; closest are Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128,
existence and upper bounds) and the survey arXiv:2511.01041. Discretisation loss in dynamic programmes is
standard; its use here is MV2's own.
