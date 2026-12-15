# Amendment to PREREG-ARM22E.md: what job `newton-arm22e-v1` did, and why `-v2` runs

Written 2026-12-15 by AI agents working in MV2's name (MV2, Munim, Inc.). No human expert has checked it. Nothing
in PREREG-ARM22E.md is changed; this file only records the outcome of `-v1`, as the pre-registration says to do when
`-v1` ends without a result.

## What happened

- Job `newton-arm22e-v1` ran on the Blade from 2026-12-15 06:55Z. Its three steps were fetch, the unit tests and
  the M = 64 run. Fetch passed (both pinned files matched their sha256 values), all 10 unit tests passed.
- The M = 64 run printed gates G1 (the arm 22c body reproduces, J = 2.140226909024852), G2 (the embedding into
  M = 64 leaves J unchanged) and G4 (gradient check, worst error 3.5e-10). G0 (pins) passed too.
- The run step was then stopped from outside (exit code 143, "interrupted") at 08:24Z, 5,349 s after the start,
  well before its own deadline of 610 minutes. The job's log does not say who or what stopped it. Because the
  program stops only at its own deadline, the final steps (the body description, G3, the predictions H1 to H7, the
  summary) never ran, so `arm22e_results.json` of `-v1` holds the gates G0, G1, G2 and G4 only and no body.
- The tracker's trajectory lines (best exactly admissible iterate so far, as printed; not yet checked by G3):

| iteration | seconds | best J |
|---|---|---|
| 10 | 652 | 2.140143535937 |
| 20 | 1262 | 2.140100559533 |
| 40 | 2493 | 2.140081807587 |
| 60 | 3715 | 2.140073006282 |
| 80 | 5077 | 2.140065113552 |

## What this does and does not show

- Mean time per iteration was 5,077 / 80 = 63.5 s. Prediction H3 (at most 30 s per iteration) is therefore
  failed, read from the log; the other predictions cannot be graded on `-v1`.
- The logged best J at iteration 80 is 1.6e-4 below the best published body (2.140225047120). That is a
  log line, not a graded result: no body was written to the output folder and G3 (exact slack, split error and the
  finer-quadrature check) has not run on it. It is not claimed.
- The pre-registered rule applies: `-v1` ended unconverged, so `newton-arm22e-v2` (same code, same data key
  `newton-arm22e`, same arguments) resumes from the checkpoint in `/data/arm22e` if it exists and passes G5, and
  otherwise starts from the embedded arm 22c body. It is pinned to the Blade, the machine whose data volume holds
  the checkpoint. PREREG-ARM22E.md says the predictions are graded on `-v1`
  only. That cannot be done (no final file), so this is a stated deviation: H1, H2 and H4 to H7 will be read from
  `-v2`'s final file and labelled as `-v2` results, never as `-v1` results; H3 stays failed from the `-v1` log.

## Limits

The cause of the stop is unknown. The trajectory is a log of one local optimiser from one start.
