# Grade: arm 10d, plan F (PREREG-COUPLED-FINER.md)

MV2 of Munim, Inc., graded 2026-12-04 about 07:40-08:30 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-COUPLED-FINER.md (2026-12-02) before any run;
**no human has checked this grade.**

## The run

* Compete job `newton-coupled-finer-f-v1`: Blade, python:3.12, numpy 2.1.3, 1 CPU, 1 GB; 2026-12-03 22:00:47
  to 2026-12-04 01:44:15 UTC (programme 12,381 s, peak 0.46 GB), through `run_from_repo.py coupled-finer-F` at
  commit `4a824a472c866df22a77f82ea64b21045de01428`.
* Outputs, unchanged: `results10d/plan-F/`. Plan E (`newton-coupled-finer-e`) has not reported; its runs and the
  predictions that need it are not graded here.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| H0 tests | **pass** | test_coupled_finer: Ran 9, OK; test_coupled_fine: Ran 8, OK; test_coupled_bound: Ran 12, OK |
| H1 reproduction | **pass** | Bogosel (100, 8000) = 1.4038054819003556, identical to plan B of arm 10b |
| H2 each run | **pass (3 of 3)** | every `checks` entry true; path recomputation relative difference 0; bands 487, 1,942, 3,882 (<= 32,767) |

## Values (bound_lo)

| perimeter bound | N | M | value | model (section 3) | measured - model | seconds |
| --- | --- | --- | --- | --- | --- | --- |
| Bogosel | 100 | 8,000 | 1.4038054819003556 (reproduction) | 1.403805 | - | 2 |
| Bogosel | 800 | 128,000 | 1.4462574468770886 | 1.446072 | +0.000185 | 1,860 |
| elementary | 800 | 256,000 | 1.4383590830594337 | 1.438179 | +0.000180 | 10,478 |

## Claim (rule of section 5)

Largest passing values over arms 10, 10b and 10d: Bogosel 1.44626 (this plan) and elementary 1.43836 (this
plan), so min J_inf >= 1.446 and >= 1.438 for the uncorrected programme. Both are **below** the node-split
floors 1.459 and 1.440 (GRADE-COUPLED-SPLIT.md, GRADE-FLOOR-VERIFY-SPLIT.md), which stand. Nothing published
changes.

## Predictions

| prediction | result |
| --- | --- |
| PG1 (70%) Bogosel (800, 256000) in [1.450, 1.459] | not graded (plan E) |
| PG2 (65%) Bogosel (400, 128000) > Bogosel (800, 128000) | not graded (plan E) |
| PG3 (60%) Bogosel (400, 128000) within 0.003 of 1.450942 | not graded (plan E) |
| PG4 (60%) elementary (800, 256000) in [1.434, 1.442] | **held** (1.43836) |
| PG5 (45%) all four new runs within 0.002 of the model | **partly graded:** both runs of this plan within 0.0002; plan E's two runs pending |

## What it means (exploratory; not a bound)

The two-term error model was fitted to three values of arm 10b plan B before any of these grids ran. It has now
predicted seven unseen grids (five in GRADE-COUPLED-FINE-A.md, two here, from N = 100 to 800 and M = 32,000 to
256,000) within 0.0002 each. The model's limits are V* = 1.4667 (Bogosel) and 1.4502 (elementary) for the
uncorrected programme, and the node-split programme's Richardson and Aitken limits are 1.4657-1.4672
(GRADE-COUPLED-SPLIT.md). **The coupled level-set method ends near 1.467**, short of its proved ceiling pi/2.
More compute on this method cannot move the floor by more than about 0.008. A higher floor has to come from a
stronger inequality (the inradius arms 13x), not from finer grids.

## Limits

One run on one machine; a written rounding bound (relative error < 1e-13 for N <= 800) with a margin of 1e-9,
not interval arithmetic; Bogosel values assume Bogosel's Theorem 6 (arXiv:2402.05648). Made with AI agents
working in MV2's name.
