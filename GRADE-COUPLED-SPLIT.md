# Grade: arm 10c, plans C and D (PREREG-COUPLED-SPLIT.md)

MV2 of Munim, Inc., graded 2026-12-02 about 22:10-23:00 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-COUPLED-SPLIT.md (commit b81844e) before any
run; **no human has checked this grade.** The adversarial review of Lemma 7 that section 5 asks for before
any article update is in REVIEW-LEMMA7.md.

## The runs

* Both plans ran on Inspiron (Linux, 4 threads, 15 GB), not in the shared compete queue, which was blocked on
  memory. Queue script `inspiron/run_queue_1202.sh` (systemd user unit, nice 10), each plan through
  `run_from_repo.py` at the current main commit, exactly as its compete job would run it. Python 3.14.4,
  numpy 2.5.5 (the compete image pins numpy 2.1.3; the programme uses only basic float64 array arithmetic).
* Commit run: `e1d200982a46531d6d925cabdb7a0c9c96958e92` (`results10c/plan-*/COMMIT.txt`); sha256 of every .py
  file in `results10c/plan-*/sha256.txt` (coupled_split.py 20f00f54..., coupled_bound.py 9d93c0fa..., the same
  coupled_bound.py as the graded arm 10b run).
* Plan C: started 2026-12-02 18:22:43 UTC, ended 19:12:24 UTC, exit 0. Plan D: started 18:22:43 UTC, ended
  21:28:36 UTC, exit 0 (`results10c/queue.log`).
* Outputs, unchanged: `results10c/plan-C/` and `results10c/plan-D/` (stdout.txt, unittest_coupled_split.txt,
  unittest_coupled_bound.txt, runner_exit_codes.json, COMMIT.txt, sha256.txt, split_out/coupled_split_results.json),
  `results10c/RUN-INFO.txt`, `results10c/queue.log`. runner-stdout.txt is committed with the home directory shown
  as ~ and nothing else changed.
* The compete copies (`newton-coupled-split-c-v1`, `-d-v1`) are still queued. If they run, they will be compared
  with these values in a note; the programme is deterministic.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| G0 tests | **pass** (both plans) | test_coupled_split: Ran 12, OK (C 561 s, D 563 s); test_coupled_bound: Ran 12, OK; no skips; at the run's commit, in the same job. The 12 include brute force over every index path, split = False equals the published `coupled_bound.dp`, subgradient brackets on 3,000 points, plain <= split <= Jensen on known and 60 random profiles, and the uncoupled programme below 0.92449 |
| S0 soundness | **pass** (both plans) | C: elem (100, 8000) without coupling or constraints = 0.9191693520941215; D: elem (60, 4000) = 0.9156813680999087; both <= closed form 0.924498... |
| G2 each run | **pass (11 of 11)** | every `checks` entry true in every run; path recomputation relative difference <= 1.22e-15 (limit 1e-12); no cap hit; all values <= pi/2 and below the record |

## Values (bound_lo = computed minimum x (1 - 1e-9))

| plan | perimeter bound | N | M | split value | published programme, same grid | seconds |
| --- | --- | --- | --- | --- | --- | --- |
| C | elementary, uncoupled [S0] | 100 | 8,000 | 0.9191693520941215 | 0.886057 | 56 |
| C | Bogosel | 100 | 8,000 | 1.4357196213233037 | 1.403805482 | 92 |
| C | Bogosel | 200 | 16,000 | 1.4501301435806346 | 1.4179085187920013 | 337 |
| C | elementary | 200 | 16,000 | 1.4329089645569293 | 1.402144090 | 315 |
| C | Bogosel | 400 | 32,000 | 1.457936788539019 | - | 1,470 |
| D | elementary, uncoupled [S0] | 60 | 4,000 | 0.9156813680999087 | - | 18 |
| D | Bogosel | 200 | 32,000 | 1.451541848506826 | - | 1,197 |
| D | Bogosel | 400 | 16,000 | 1.4557203332733246 | - | 399 |
| D | elementary | 400 | 32,000 | **1.4408527869379417** | - | 1,427 |
| D | Bogosel | 800 | 32,000 | **1.4595811261612615** | - | 1,719 |
| D | Bogosel | 400 | 64,000 | 1.4588615508632568 | - | 5,632 |

The known index paths behave as Lemma 7 says (plain <= split <= Jensen with the true drops). For example at
Bogosel (400, 64000): cone 3.079244424 / 3.117792342 / 3.118179192, radial 2.174844909 / 2.203849690 /
2.204051325, ceiling 1.542513132 / 1.561877621 / 1.561997586. The split charge closes about 99% of the gap
between the published charge and the Jensen sum on these paths, which is the first-order area-grid loss.

## Claim (rule of section 5)

* **min J_inf >= 1.459** for every admissible body, assuming Bogosel's Theorem 6 (arXiv:2402.05648):
  1.4595811261612615 (plan D, Bogosel (800, 32000)) rounded down. Previous published floor: 1.442.
* **min J_inf >= 1.440**, elementary (no outside theorem): 1.4408527869379417 (plan D, elementary
  (400, 32000)) rounded down. Previous: 1.426.

With the certified record body (GRADE-RUN8.md): **1.459 <= min J_inf <= 2.13980345235297630**, a ratio of
1.467. Section 5 also asks that a second agent try to break Lemma 7 before the article is updated:
REVIEW-LEMMA7.md (no flaw found).

## Predictions

| prediction | result |
| --- | --- |
| PS1 (75%) Bogosel (200, 16000) >= 1.4329 | **held** (1.45013) |
| PS2 (65%) unc. elementary (100, 8000) >= 0.915 | **held** (0.91917) |
| PS3 (55%) best Bogosel over both jobs >= 1.445 | **held** (1.45958) |
| PS4 (60%) elementary (200, 16000) >= 1.420 | **held** (1.43291) |
| PS5 (60%) (400, 32000) - (200, 16000) in [0.003, 0.012] | **held** (0.00781) |
| PS6 (65%) (200, 32000) - (200, 16000) <= 0.004 | **held** (0.00141; graded by hand across plans) |
| PS7 (60%) split (200, 16000) >= arm 10b Bogosel (200, 64000) | **not graded**: arm 10b plan A has not run |

PS2 and PS6 both held, so section 2 of PREREG-COUPLED-FINE.md was right: the area grid was the main loss at
80 area cells per height step. The split charge at (100, 8000) (1.43572) already beats the published programme
at (100, 64000) (1.43350, arm 10b) with one eighth of the area cells.

## Where the method stops (exploratory; not a bound)

Along the published ratio M = 80 N the Bogosel values are 1.435720 (N = 100), 1.450130 (200), 1.457937 (400):
steps 0.014411 and 0.007807, ratio 1.846. Richardson with a 1/N error gives 1.46574; Aitken's delta-squared
gives 1.46717. Arm 10b's two-term error model, fitted to different runs of the uncorrected programme
(PREREG-COUPLED-FINER.md), put the limit at 1.46665. Two different corrections of the same theorem now point
to a continuum limit of about **1.466-1.467**. The remaining loss of the split programme is the time grid
(Jensen inside a cell). This method will therefore end near 1.467, well short of its proved ceiling pi/2; a
floor beyond that needs the inradius arms (PREREG-ARM13C.md, PREREG-ARM13S.md; see GRADE-ALLBODIES-HALF.md).

## What is not yet checked

* The 10v directed-rounding programme (PREREG-FLOOR-VERIFY.md, queued) re-evaluates the Lemma 6 programme only.
  It does not cover the node-split credit. The new floors rest on the written rounding bound of section 3
  (relative error < 4e-13, margin 1e-9), not on directed rounding.
* One run of one implementation on one machine for each value. The implementation matched brute force and the
  published programme on small grids and recomputed its own optimal path with scalar reference functions.

## Limits

Floating-point evaluation with a written rounding argument and a relative margin of 1e-9, not interval
arithmetic; 1.459 assumes Bogosel's Theorem 6 (an arXiv preprint), 1.440 does not. Lemma 7's proof has been
read by AI agents only (its author run and a separate review run). Made with AI agents working in MV2's name.
