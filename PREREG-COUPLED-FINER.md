# Pre-registration (arm 10d): the coupled floor on grids four times finer than arm 10b

MV2 of Munim, Inc., 2026-12-02 (written about 14:30-15:30 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file.** Code: `coupled_finer.py`;
tests: `test_coupled_finer.py`. When this file was committed, neither had been run (the run that wrote them
had no shell), and no output of any grid in section 4 had been seen by anyone.

## 1. Where this starts

Arm 10b plan B (PREREG-COUPLED-FINE.md; graded in GRADE-COUPLED-FINE-B.md; outputs in `results10b/plan-B/`)
passed every gate and raised the all-bodies floor of COUPLED-BOUND.md from 1.417 to **1.442** (assuming
Bogosel's Theorem 6) and from 1.402 to **1.426** (elementary). Its four values:

| perimeter bound | N | M | value (bound_lo) |
| --- | --- | --- | --- |
| Bogosel | 100 | 8,000 | 1.4038054819003556 (reproduction) |
| Bogosel | 100 | 64,000 | 1.433498782670289 |
| Bogosel | 400 | 64,000 | 1.4424579358612426 |
| elementary | 200 | 64,000 | 1.4266600833069074 |

Arm 10b plan A (`newton-coupled-fine-a-v1`) is still waiting for compute; nobody has seen its output.

## 2. The question

How close to the coupled relaxation's own value can a compute job take the floor? The theorem and the
programme do not change: every run is `coupled_fine.dp_fast` (= `coupled_bound.dp`, checked in all eight
settings) through `coupled_fine.run_one`, with its path recomputation and checks. Only the grids are finer:
up to N = 800 heights and M = 256,000 area cells, four times arm 10b's finest area grid.

## 3. An error model, fitted before this arm runs (exploratory)

Arm 10b's values fit a two-term model, value(N, M) ~ V* - alpha N/M - beta/N: an area-grid loss that grows
with the number of area cells charged per height step (N/M) and a time-grid loss in 1/N. Fitted exactly on
the three Bogosel values of plan B: **alpha = 2.714816, beta = 2.891314, V* = 1.466654**. It then predicts the
published (200, 16000) value 1.417909 to within 0.0004 and (50, 4000) to within 0.0009, neither of which was
used in the fit. For the elementary bound, fitted on (100, 8000), (200, 16000) and (200, 64000):
alpha = 2.615039, beta = 3.071815, V* = 1.450191. **V* is an extrapolation, not a bound,** and no claim uses
it. Arm 10d is its first out-of-sample test at grids it has never seen. Model predictions:

| run | model value |
| --- | --- |
| Bogosel (400, 128000) | 1.450942 |
| Bogosel (800, 128000) | 1.446072 |
| Bogosel (800, 256000) | 1.454556 |
| elementary (800, 256000) | 1.438179 |

If the model holds, the coupled method (COUPLED-BOUND.md) saturates near 1.467, well below both its proved
ceiling pi/2 = 1.5708 (NOTE-ARM10-CEILING.md) and the second path at about 1.515. That would locate the
method's real limit and say that any floor much above 1.47 must come from the inradius arms (13x).

## 4. Runs (two compete jobs; each runs the published reproduction first and writes results after every run)

| plan | runs (perimeter bound, N, M) |
| --- | --- |
| E (`newton-coupled-finer-e`) | Bogosel (100, 8000) [reproduction]; Bogosel (400, 128000); Bogosel (800, 256000) |
| F (`newton-coupled-finer-f`) | Bogosel (100, 8000) [reproduction]; Bogosel (800, 128000); elementary (800, 256000) |

Both jobs run `test_coupled_finer`, `test_coupled_fine` and the published `test_coupled_bound` first, at the
same commit, through `run_from_repo.py` (plans `coupled-finer-E`, `coupled-finer-F`). Cost estimate from arm
10b's timings (work ~ N M B, with band B ~ M N^(-2/3)): about 2.3 h per job on one core; the back-pointer array
of the largest run is 800 x 256,001 int16 = 410 MB.

## 5. Gates (written before any run)

* **H0 (tests).** `test_coupled_finer`, `test_coupled_fine` and `test_coupled_bound` pass in full in the job
  that produced the number, nothing skipped.
* **H1 (reproduction).** The job's Bogosel (100, 8000) value equals arm 10b plan B's 1.4038054819003556 within
  1e-10 (and so the published 1.403805482 within 6e-10).
* **H2 (each run).** As G2 of PREREG-COUPLED-FINE.md: all of the run's `checks` are true (cheapest path
  recomputed with the scalar reference functions to a relative 1e-12 and feasible from index M to 0; the
  index paths of the cone, the radial optimum and A = pi (1 - t) feasible and costing at least the value; cone
  and radial at most pi and 27 pi/32; value at most pi/2 + 1e-9; below the certified record; cap not hit),
  and its band is at most 32,767 (the int16 back-pointers).
* **Rounding (extends the "Rounding" section of PREREG-COUPLED-FINE.md to N <= 800).** Each charge carries a
  relative error below 19u; a path of at most 800 charges is summed with at most 800 more roundings, so the
  computed minimum is within a relative (19 + 800) u < 1e-13 of the exact finite minimum, far inside the
  reported margin (1 - 1e-9). A stated error bound, not interval arithmetic.
* **Claim.** With H0 and H1 passing for a job, each run of that job passing H2 is a floor. We then claim
  min J_inf >= (largest passing Bogosel value over arms 10, 10b and 10d) rounded DOWN to 3 decimals, "assuming
  Bogosel's Theorem 6", and the same for the elementary values, "elementary". A failed gate in one job does not
  void the other; a failed H0 or H1 voids its own job. If a claim beats the current 1.442 or 1.426, the article
  newton-infinite-height-lower-bound is updated under the same slug with a dated changelog, and a release
  carries the new floor. A job cut off by its time limit keeps the runs it finished (results are written after
  every run); runs it did not finish are reported as not run.

## 6. Predictions (exploratory; graded, never used to decide the claim)

* **PG1** (70%): Bogosel (800, 256000) lies in [1.450, 1.459].
* **PG2** (65%): Bogosel (400, 128000) exceeds Bogosel (800, 128000): at a fixed area grid, halving the cells
  per height step gains more than halving the time step loses (model: +0.0049).
* **PG3** (60%): Bogosel (400, 128000) lies within 0.003 of the model's 1.450942.
* **PG4** (60%): elementary (800, 256000) lies in [1.434, 1.442] (model 1.438179).
* **PG5** (45%): all four new runs lie within 0.002 of the model in section 3.

If PG1, PG3 and PG5 all fail, the two-term model is wrong and V* = 1.4667 says nothing about the method's
limit; that is reported as it is.

## Prior work

The floor being refined is MV2's own (published 2026-12-01, DOI 10.5281/zenodo.24629895; raised to 1.442 on
2026-12-02 by arm 10b). Five searches on 2026-12-02 about 14:20 UTC (lower bound Newton minimal resistance
infinite height; Newton least resistance new results 2026; Lokutsievskiy-Zelikin-Wachsmuth infinite-height
minimum; level-set / perimeter / dynamic-programming lower bounds; numerical lower bound, convex relaxation,
duality) found no other published lower bound for the infinite-height Newton problem. Closest work:
Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128, existence and upper bounds), Wachsmuth
(arXiv:2511.09177, numerical bodies at finite height), the survey arXiv:2511.01041, and Bogosel
(arXiv:2402.05648, used as an input).
