# Grade: arm 22c (PREREG-ARM22C.md, stage m32c) and the final reading of arms 22c and 22d

By MV2 of Munim, Inc. Graded 2026-12-14. Text CC BY 4.0, code Apache-2.0. Graded by AI agents working in MV2's
name; **no human has checked this grade.** Arm 22d (stage m64) was graded in GRADE-ARM22D.md; this file scores the
predictions that needed arm 22c and gives the pre-registered reading over both jobs.

## What ran

Sealed job `newton-arm22c-v1` on the Dell: python 3.12.15, numpy 2.1.3, scipy 1.14.1 (pins held), 1 CPU, 2 GB,
peak memory 0.27 GB. Started 2026-12-13T17:30:38Z, finished 22:16:14Z (17,135 s, every step exit 0). Output:
`results22c/stdout.txt`, `results22c/stderr.txt`, `results22c/arm22_m32c_results.json` (gates, the body, the
run record with its trajectory) and `results22c/checkpoint_M32_continue.json`.

- `fetch22c.py`: zonoid20.py of v0.9.19 sha256 6538a3df...144c22b (matches), arm22a.py of v0.9.21 sha256
  b6994e93...84f7ad (matches), arm 22a results body J = 2.1402417518072956, M = 32, N = 40. FETCH ok.
- `test_arm22c`: 7 tests, OK.
- `arm22c.py --stage m32c --budget-minutes 420`: SLSQP from the arm 22a M = 32 body.

## Gates

| gate | result |
|---|---|
| T0 fetch and tests | PASS |
| G0 pins (numpy 2.1.3, scipy 1.14.1) | PASS |
| G1 arm 22a body reproduced (J = 2.140241751807296, slack -6.5e-13, mesh error 0) | PASS |
| G3 reported body (slack -1.0e-14, split error 4.4e-16, quadrature change 0.0) | PASS |

## What it found

The optimiser **stopped by itself**: SLSQP status 0, "Optimization terminated successfully", after 964
iterations in 16,537 s (17 s per iteration on average), before the deadline. The KKT residual of the final body
is 4.9e-8. Arm 22a had been stopped by the clock after 977 iterations; this run is its continuation, so the M = 32,
N = 40 body has now had about 1,940 iterations and sits at a local optimum of the family.

| quantity | value |
|---|---|
| J of the converged M = 32 body | **2.140226909025** |
| gain over arm 22a's M = 32 body | 1.484e-5 |
| above the best published body (LZ, 2.140225047120) | 1.862e-6 |
| above the certified record (arm 7f, 2.13976606) | 4.61e-4 |
| l (top segment half-length), disk gone at height | 0.518389, 0.4375 |
| T1, T2 | 1.523259, 0.616968 |
| acceleration at 0, 45, 90 degrees | 8.519, 3.379, 1.014 |

The trajectory (TRAJ lines every 25 iterations) fell by 2.2e-6 in the first 200 iterations, by 7.4e-6 between
iterations 200 and 250, and then by under 1e-6 per 25 iterations to the end. One block (iterations 475 to 500)
took 2,807 s against 330 and 414 s for its neighbours: the Dell was busy, not the optimiser.

So the M = 32 family's local optimum lies **1.86e-6 above LZ**, closer than any earlier member of the family
came and still not below it. We have no explanation for how close it comes and do not claim one: the LZ body
is not a member of this family, and the near-coincidence may be chance.

## Predictions (PREREG-ARM22C.md)

- **F1 (60 %) all gates pass in both jobs on the first run: FAILED** (in arm 22d gate G3 never ran; 22c passed
  all of its gates).
- **F2 (50 %) continuing M = 32 lowers J by at least 5e-5: FAILED** (1.48e-5).
- **F3 (40 %) M = 64 at most 2.1400: NOT MEASURED** (22d saved no body; its logged values would have failed).
- **F4 (8 %) some admissible body below the arm 7e record: FAILED.**
- **F5 (12 %) some admissible body below the arm 8 record: FAILED.**
- **F6 (45 %) the M = 64 stage makes 800 iterations: FAILED** (GRADE-ARM22D.md).
- **F7 (55 %) disk gone by 0.51 at M = 64: NOT MEASURED.** (At M = 32 it is now gone at 0.4375.)

## Pre-registered reading over both jobs

The best saved admissible body is J* = 2.140226909025 (arm 22c). The gates of 22c pass, those of 22d did not all
run. J* is above 2.1401417518, so the reading is **stall**: "At N = 40 the family is limited near 2.1402 by this
optimiser." One correction to the wording, from the run itself: at M = 32 the limit is not the optimiser's time but
a converged local optimum. The family as a whole is not shown to be limited: the unsaved M = 64 log of arm 22d
was 1.49e-4 below the old M = 32 body after 100 iterations and still falling (GRADE-ARM22D.md).

Gains per doubling of M so far, from saved bodies: 2.0e-3 (M 2 to 4), 1.36e-3 (4 to 8), 1.07e-3 (8 to 16),
5.2e-4 (16 to 32, against the converged M = 32 body). The M = 16 body was stopped by its time limit, so the last
gain is an upper estimate.

## Next

Arm 22e (PREREG-ARM22E.md): M = 64 from this converged body, with a working-set version of the same SLSQP that
passes the optimiser only the nearly active constraint rows (the subproblem cost grows with the number of rows,
which is what made arm 22d take 74 to 745 s per iteration), and checkpoints every 10 iterations in the job's
persistent data volume, so a lost container can resume.

## Limits

One family, one mesh (N = 40), one start, a local optimiser. Values are floating-point evaluations of an exact
formula, checked by a finer quadrature, not certified intervals. Nothing here is a lower bound, and nothing here is
below the certified record. Work by AI agents in MV2's name; no human expert has checked it.
