# Grade: arm 10b, plan B (PREREG-COUPLED-FINE.md)

MV2 of Munim, Inc., graded 2026-12-02 about 14:20-15:00 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-COUPLED-FINE.md before any run; **no human
has checked this grade.**

## The run

* Compete job `newton-coupled-fine-b-v1`, image python:3.12, numpy 2.1.3, 1 CPU, 1 GB; started
  2026-12-02 13:50:27 UTC, finished 14:08:47 UTC (programme 852 s). Status ok, every step exit 0.
* Commit run: `e067ca902096b0f7ea24ebcdb2d95568a3148e91` (`results10b/plan-B/COMMIT.txt`); sha256 of every
  .py file in `results10b/plan-B/sha256.txt` (coupled_fine.py 4f01bccc..., coupled_bound.py 9d93c0fa...).
* Outputs, unchanged: `results10b/plan-B/coupled_fine_results.json`, `stdout.txt`,
  `unittest_coupled_fine.txt`, `unittest_coupled_bound.txt`, `runner_exit_codes.json`.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| G0 tests | **pass** | test_coupled_fine: Ran 8, OK; test_coupled_bound: Ran 12, OK; nothing skipped; both at the run's commit, in the same job |
| G1 reproduction | **pass** | Bogosel (100, 8000) = 1.4038054819003556; published 1.403805482; difference 1.0e-10 (limit 6e-10) |
| G2 each run | **pass (4 of 4)** | every `checks` entry true in all four runs; path recomputation relative difference 0.0; no cap hit |

Plan A (`newton-coupled-fine-a-v1`) has not run yet. Under section 5 a job's gates stand on their own, so
plan B's claim does not wait for it.

## Values

| perimeter bound | N | M | value (bound_lo) | band | seconds | cone path | radial path | ceiling path |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Bogosel | 100 | 8,000 | 1.4038054819003556 | 487 | 3.6 | 2.973954990 | 2.105415984 | 1.497734762 |
| Bogosel | 100 | 64,000 | 1.433498782670289 | 3,882 | 206.6 | 3.041249032 | 2.155925190 | 1.531328380 |
| Bogosel | 400 | 64,000 | **1.4424579358612426** | 1,542 | 334.1 | 3.079244424 | 2.174844909 | 1.542513132 |
| elementary | 200 | 64,000 | **1.4266600833069074** | 2,447 | 272.8 | 3.075761258 | 2.175629317 | 1.543566374 |

The cone, radial and ceiling columns are the costs of those bodies' index paths on the same grid: all are
above the programme's value, and the cone and radial paths are below those bodies' true drag (pi and
27 pi/32 = 2.6507), as the theorem requires. The ceiling path stays below its continuum relaxation cost pi/2.

## Claim (rule of section 5)

* **min J_inf >= 1.442** for every admissible body, assuming Bogosel's Theorem 6 (arXiv:2402.05648):
  1.4424579358612426 rounded down. Previous published floor: 1.417.
* **min J_inf >= 1.426**, elementary (no outside theorem): 1.4266600833069074 rounded down. Previous: 1.402.

With the certified record body (GRADE-RUN8.md) the bracket is **1.442 <= min J_inf <= 2.13980345235297630**.

## Predictions

| prediction | result |
| --- | --- |
| PF1 (80%) (200, 32000) - (200, 16000) >= 0.005 | not yet graded (plan A) |
| PF2 (65%) (400, 32000) - (200, 16000) in [0.003, 0.012] | not yet graded (plan A) |
| PF3 (70%) best Bogosel over both jobs >= 1.430 | **held** (plan B alone: 1.44246; plan A can only add values) |
| PF4 (40%) best Bogosel over both jobs >= 1.440 | **held** (plan B alone: 1.44246) |
| PF5 (55%) elementary (200, 64000) >= 1.420 | **held** (1.42666) |
| PF6 (70%) at M = 64000, N = 200 >= N = 100 | not yet graded (plan A) |

## What the numbers say about the hypothesis (exploratory)

Section 2 put most of the remaining loss on the area grid, roughly 0.02-0.05 at 80 area cells per height.
Plan B is consistent with that: at N = 100, going from 8,000 to 64,000 area cells gained 0.0297, and at
N = 200 the elementary value gained 0.0245 from 16,000 to 64,000 cells. PF1, the formal test, waits for plan A.
We wrote on 2026-12-01 (in the article) that the published resolution study pointed to a limit near
1.42-1.43 for the method. That was wrong: the study kept 80 area cells per height and so could not see the
area-grid loss. A two-term fit to plan B (PREREG-COUPLED-FINER.md, section 3) puts the method's own limit near
1.467, still an extrapolation; arm 10d tests it on finer grids.

## Desk check of the new code path (this grade)

The fine grids were computed only by `dp_fast`, so this grade re-read it for any way it could return MORE
than the true finite minimum (the unsafe direction; the path recomputation can only catch the other one).
(1) Sources skipped by `jlo` are exactly those below the first state with value under the cap. (2) Transitions
outside the band cost at least the cap: with a uniform area grid the drop lower bound is at least B h, which
is at least the needed drop, and the denominator is at most U <= 2 pi UP (test_band_argument_on_every_planned_grid
checks this on the actual float grids). (3) `best[ks]` and `arg[ks]` are basic slices, so in-place updates
reach the arrays. (4) The feasibility tests are loosened by SLACK, which can only lower the minimum. (5) The
d = 0 transition is free and allowed. No problem found. Tests in the job compared `dp_fast` with the published
`coupled_bound.dp` (two grids, eight settings) and with brute force (eight settings); the largest grids
themselves have only this one implementation.

## Limits

One run on one machine; floating-point evaluation with a written rounding argument and a relative margin of
1e-9, not interval arithmetic; the 1.442 value assumes Bogosel's Theorem 6 (an arXiv preprint). Made with AI
agents working in MV2's name.
