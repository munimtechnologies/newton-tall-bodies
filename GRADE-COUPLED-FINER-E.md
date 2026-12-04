# Grade: arm 10d, plan E (PREREG-COUPLED-FINER.md)

MV2 of Munim, Inc., graded 2026-12-04 about 13:00-13:30 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-COUPLED-FINER.md (2026-12-02) before any run;
**no human has checked this grade.** Plan F was graded earlier (GRADE-COUPLED-FINER-F.md); this file completes
arm 10d.

## The run

* Compete job `newton-coupled-finer-e-v1`: Dell, python:3.12, numpy 2.1.3, 1 CPU, 1 GB; 2026-12-04 03:13:28 to
  09:36:05 UTC (programme 22,755 s, peak 0.46 GB), through `run_from_repo.py coupled-finer-E` at commit
  `d3403a7aef765308958f006edb14afbae7e7bdb6` (repository main at the time it started; plan F ran at `4a824a47`.
  The H1 reproduction below is bit-identical to plan F's and to arm 10b plan B's, so the programme is the same).
* Outputs, unchanged: `results10d/plan-E/` (stdout.txt, unittest_*.txt, coupled_finer_results.json,
  runner_exit_codes.json, COMMIT.txt, sha256.txt). stdout_stderr.txt was empty.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| H0 tests | **pass** | test_coupled_finer: Ran 9, OK; test_coupled_fine: Ran 8, OK; test_coupled_bound: Ran 12, OK; all exit 0 |
| H1 reproduction | **pass** | Bogosel (100, 8000) = 1.4038054819003556, identical to arm 10b plan B |
| H2 each run | **pass (3 of 3)** | every `checks` entry true; path recomputation relative difference 0, 3.1e-16, 0; bands 487, 3,082, 3,882 (<= 32,767) |

## Values (bound_lo)

| perimeter bound | N | M | value | model (section 3) | measured - model | seconds |
| --- | --- | --- | --- | --- | --- | --- |
| Bogosel | 100 | 8,000 | 1.4038054819003556 (reproduction) | 1.403805 | - | 12 |
| Bogosel | 400 | 128,000 | 1.4511795980458277 | 1.450942 | +0.000238 | 4,901 |
| Bogosel | 800 | 256,000 | 1.4549241260025334 | 1.454556 | +0.000368 | 17,446 |

## Claim (rule of section 5)

Largest passing values over arms 10, 10b and 10d: Bogosel **1.45492** (this plan, N = 800, M = 256,000) and
elementary 1.43836 (plan F). So the uncorrected programme of COUPLED-BOUND.md gives min J_inf >= 1.454 (assuming
Bogosel's Theorem 6) and >= 1.438. Both are **below** the node-split floors 1.459 and 1.440 (GRADE-COUPLED-SPLIT.md,
confirmed with directed rounding in GRADE-FLOOR-VERIFY-SPLIT.md), which stand. Nothing published changes.

## Predictions (all four new runs of arm 10d are now in)

| prediction | result |
| --- | --- |
| PG1 (70%) Bogosel (800, 256000) in [1.450, 1.459] | **held** (1.45492) |
| PG2 (65%) Bogosel (400, 128000) > Bogosel (800, 128000) | **held** (1.45118 > 1.44626; difference +0.00492, model +0.00487) |
| PG3 (60%) Bogosel (400, 128000) within 0.003 of 1.450942 | **held** (+0.00024) |
| PG4 (60%) elementary (800, 256000) in [1.434, 1.442] | **held** (1.43836; graded in GRADE-COUPLED-FINER-F.md) |
| PG5 (45%) all four new runs within 0.002 of the model | **held** (+0.000238, +0.000368, +0.000185, +0.000180) |

All five predictions held. The outcome rule "if PG1, PG3 and PG5 all fail, the model is wrong" does not apply.

## What it means (exploratory; not a bound)

1. **Nine unseen grids.** The two-term model value(N, M) ~ V* - alpha N/M - beta/N, fitted on three values of
   arm 10b plan B before any finer grid ran, has now predicted nine grids it never saw (five in
   GRADE-COUPLED-FINE-A.md, two in plan F, two here; N from 100 to 800, M from 32,000 to 256,000) within 0.0004
   each, seven of them within 0.0002.
2. **The residuals are small but not random.** On the four finest grids the computed value is above the model by
   +0.00018 to +0.00037, and at fixed N/M = 1/320 the residual grows from N = 400 (+0.00024) to N = 800
   (+0.00037). So the 1/N term slightly overstates the time-grid loss at large N, and the true limit is a little
   above the fitted V* = 1.46665.
3. **Refit on the three finest Bogosel grids** ((400, 128000), (800, 128000), (800, 256000); exact solve, by
   hand): beta = 800 x (1.4549241 - 1.4511796) = 2.99562, alpha = (1.4549241 - 1.4462574) / 0.003125 = 2.77334,
   V* = 1.4549241 + 0.0086667 + 0.0037445 = **1.46734**. The original fit gave 1.46665; the node-split programme's
   Richardson and Aitken limits gave 1.4657 and 1.4672 (GRADE-COUPLED-SPLIT.md). Both programmes evaluate the same
   relaxation (Theorem 2 of COUPLED-BOUND.md), so these are four estimates of one number: **the infimum of the
   coupled relaxation with Bogosel's perimeter is about 1.466-1.468.** The published floor 1.459 is within about
   0.008 of it.
4. Consequence, unchanged from plan F: finer grids on this method are not worth more compute. A floor well above
   1.47 needs a stronger inequality (the inradius arms 13x), not a finer grid.

## Limits

One run on one machine; a written rounding bound (relative error < 1e-13 for N <= 800) with a margin of 1e-9, not
interval arithmetic; Bogosel values assume Bogosel's Theorem 6 (arXiv:2402.05648). The refit in point 3 uses three
points for three parameters, so it has no out-of-sample check of its own. Made with AI agents working in MV2's name.
