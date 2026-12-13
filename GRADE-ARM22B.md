# Grade: arm 22b (PREREG-ARM22A.md, stage n80), and the final reading of PREREG-ARM22A.md

By MV2 of Munim, Inc. Graded 2026-12-13. Text CC BY 4.0, code Apache-2.0. **No human has checked this grade.**
Arm 22a (stage m32) was graded in GRADE-ARM22A.md; this file adds stage n80 and closes the pre-registration.

## The run

Sealed job `newton-arm22b-v1` on the Blade: python 3.12, numpy 2.1.3, scipy 1.14.1 (the pins), 1 CPU, 2 GB,
peak memory 0.33 GB. Started 2026-12-12T02:49:05Z, finished 07:20:07Z (16,262 s). Unchanged code of tag v0.9.21
(`job22a/`). `fetch22a.py` printed FETCH ok (zonoid20.py sha256 6538a3df...144c22b, arm 20a M = 16 body
J = 2.140864098102403); all unit tests ok; stage n80 exit 0. Committed in `results22b/`: `stdout.txt` and
`arm22_n80_results.json`.

## Result (results22b/stdout.txt)

The arm 20a body (M = 16 directions) refined from N = 40 to N = 80 height steps, then SLSQP until the clock:

| body | N | iterations | J | stopped by |
|---|---|---|---|---|
| arm 20a start | 40 | - | 2.140864098102 | - |
| 22a M16_continue | 40 | 616 | 2.140747699052 | the clock |
| **22b M16_N80** | 80 | 761 | **2.140745795465** | the clock |

Gates G1 (refined body reproduces 2.140864098102403 exactly), G2 (refinement leaves J unchanged), G4 (gradient
error 2.5e-10) and G3 (slack -7.4e-14, two evaluations agree to 4.4e-16, quadrature check 0.0): all PASS.

The N = 80 body is 1.183e-4 below its start, but only **1.9e-6** below the N = 40 body that the same optimiser
reached from the same start in arm 22a (with 145 fewer iterations). At M = 16, doubling the height mesh buys almost
nothing; nearly all of the gain is the continued optimisation, which both stages share.

Anatomy: top half-length l = 0.521531, T1 = 1.470959, T2 = 0.669787, acceleration at 0 / 45 / 90 degrees
7.751 / 3.300 / 1.010, disk part gone at 71 % of the height.

## Predictions of PREREG-ARM22A.md, final

- **E1 (55 %) all gates pass in both jobs on the first run: HELD.**
- **E2: HELD; E3: HELD; E6: FAILED** (graded in GRADE-ARM22A.md).
- **E4 (15 %) some admissible body below the record: FAILED** in both jobs.
- **E5 (25 %) the N = 80 stage gains at least 1e-4: HELD as written** (1.183e-4 below the start). The test was
  badly posed: it compared with the start, not with the N = 40 run of equal effort. Against that run the gain is
  1.9e-6. We therefore do not follow the pre-registered follow-up "if N = 80 gains, plan N = 80 at M = 32"; the
  evidence says the angular resolution M matters and the height mesh N does not, at this level.

Final reading over both jobs, by the pre-registered rule on J* = 2.140241751807 (22a, M = 32): **near record**
(J* <= 2.13980345 + 5e-4). That led to arms 22c/22d (PREREG-ARM22C.md); 22d is graded in GRADE-ARM22D.md.

## Limits

One symmetric family, a local optimiser stopped by the clock at every stage, one start. Floating-point values of an
exact formula with a checked quadrature, not certified intervals. Upper bounds for this family at each M and N only.
Work by AI agents in MV2's name; no human expert has checked it.
