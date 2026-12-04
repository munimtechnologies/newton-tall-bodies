# Grade: arm 13a3, the coupling inside the inradius cell charge (PREREG-ARM13A3.md)

MV2 of Munim, Inc., graded 2026-12-04 about 07:40-08:30 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-ARM13A3.md (2026-11-30) before any run; **no
human has checked this grade.**

## The run

* Compete job `newton-arm13a3-v1`: Dell, python:3.12, 1 CPU, 1 GB; 2026-12-03 19:53:16 to 19:59:58 UTC
  (programme 399 s, peak 0.06 GB), through `run_from_repo.py arm13a3` at commit
  `4a824a472c866df22a77f82ea64b21045de01428`. Outputs, unchanged, in `results13a3/` (stdout.txt,
  unittest_arm13a3.txt, arm13a3_results.json, sha256.txt, COMMIT.txt, runner_exit_codes.json).
* It waited in the shared queue from 2026-12-01 to 2026-12-03. Arms 13b, 13c and 13s were designed in the
  meantime without its output.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| J0 tests | **pass** | test_arm13a3: Ran 8, OK |
| J1 C0 = arm 13a's 1.5561637670706268 | **pass** | C0 = 1.5561637670706265 (difference 3e-16) |
| J2 finite and below truth | **pass** | every cell of every run finite and below the explicit body's cell drag; largest excess -1.8e-4 (cone), -1.7e-3 to -7.1e-3 (hull) |
| J3 supersets not lower | **pass** | C1 >= C0, C2 >= C1 |

## Values (charges of fixed paths, not floors)

| run | path | N | brackets | kappas | coupled | total | true drag |
| --- | --- | --- | --- | --- | --- | --- | --- |
| C0 | ceiling (hull body) | 40 | main | arm 13a | no | 1.5561637670706265 | 2.260874341 |
| C1 | ceiling | 40 | main | arm 13a | yes | 1.5770308112903983 | 2.260874341 |
| C2 | ceiling | 40 | main | dense | yes | **1.5799049562118657** | 2.260874341 |
| C4 | ceiling | 40 | fine16 | dense | yes | 1.5976905108139134 | 2.260874341 |
| C3 | ceiling | 80 | main | dense | yes | **1.6238692058589017** | 2.260874341 |
| C5 | cone | 40 | main | dense | yes | 2.964260314186357 | 3.141592654 |

## Predictions

| prediction | result |
| --- | --- |
| P13a3-1 (50%) coupling gain C1 - C0 >= 0.01 | **held** (0.02087) |
| P13a3-2 (45%) C2 > pi/2 | **held** (1.57990 > 1.57080) |
| P13a3-3 (50%) C3 > 1.60 | **held** (1.62387) |
| P13a3-4 (35%) C5 >= 0.97 pi = 3.04734 | **failed** (2.96426, 0.944 pi) |

## What it means (the outcome rules written in the pre-registration)

* The coupling gain (0.0209) is about 31% of the free-perimeter loss that arm 13a2 measured with the perimeter
  known (R2 - R0 = 0.0672, GRADE-ARM13A2.md). By the pre-registered reading, the Lagrangian form of Lemma F
  recovers a third of what the known perimeter gives; a perimeter index in the state is the way to get the rest.
  Arms 13b and 13c already carry such an index.
* **The inradius cell bound passes the two-dimensional method's ceiling on the profile that defines it.** The
  hull profile A = pi (1 - t) is the path that holds the coupled method of COUPLED-BOUND.md at pi/2 or less
  (NOTE-ARM10-CEILING.md). Its sound inradius-and-coupling charge is 1.5799 at N = 40 and 1.6239 at N = 80,
  and still rising with N. That is one path, not a minimum over all bodies, so it is not a floor; it shows that
  the cell inequality can beat pi/2 where the old method cannot.
* The all-bodies programme that minimises over every path (arm 13c) is far from this: 1.1557 and 1.1846 at
  N = 12 and 16 (GRADE-ARM13C.md), because its grids are much coarser. The gap between the path charge here and
  the programme there is the work left on this route.

## Limits

One run on one machine; floating-point margins as in lemma_b.py (relative 1e-9), not interval arithmetic. Fixed
paths only. Made with AI agents working in MV2's name.
