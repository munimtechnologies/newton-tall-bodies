# Interim grade of arm 7c (AMENDMENT-8): both pushes finished, test gate Q0 still pending

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0. Written by AI agents working in MV2's name; no human has checked
it. **No record is claimed in this file.** AMENDMENT-8 claims a record only if gate Q2 passes, and Q2 needs gate
Q0 (the unit tests, run in the job's main process) to pass. At the time of the copy the tests had not reported.

## What ran

- Commit `710b81e24d05925d3955ba67a1802b6a70c10f94` (the AMENDMENT-8 pre-registration), `tracked_changes=0`.
- On MV2's Linux laptop Inspiron, as one systemd user unit with a 720-minute timeout, started
  2026-11-29T16:05:45Z. Python 3.14.4, mpmath 1.3.0, numpy 2.5.5, scipy 1.18.1, torch 2.15.0+cpu.
- Copied at about 2026-11-30T00:18Z while the unit was still active. `DONE7C.txt` did not exist, stdout held only
  the `SESSION 1` line (no `Q0` line yet), and `push_results.json` had `"tests": null`.
- Files committed unchanged: `results7c-interim/runs/push-s0.json`, `results7c-interim/runs/push-s1.json`,
  `results7c-interim/push_results.json`. The final copy will go in `results7c/` once the unit has ended.

## Both pushes, from their saved state files

Both runs have `"opt_done": true` and `"status": "ok"`. Sessions ended at 23:44:21Z (s0) and 23:41:09Z (s1).

| run | start value | best exact value (90 digits, first 20 shown) | certified upper end (first 20 digits) | below the old record by |
|---|---|---|---|---|
| push-s0 | 2.139803452352976 | 2.1397761001653411302 | 2.1397761001653411302 | 2.735e-5 |
| push-s1 | 2.139816978256385 | 2.1397797166368539887 | 2.1397797166368539887 | 2.374e-5 |

Old record (certified upper end, results8/certify_results.json): 2.139803452352976302338833548242770941146289757.
The certified intervals have widths 7.6e-40 (s0) and 4.0e-40 (s1). Both certificates report every proposed hull
plane confirmed (`refuted_planes: 0`), hull area equal to the face sum exactly, area enclosing pi, and every point at
height at most 1.

## Gates and predictions, as far as they can be read now

| item | rule (AMENDMENT-8) | push-s0 | push-s1 |
|---|---|---|---|
| Q0 | tests pass, nothing skipped | **pending** | **pending** |
| Q1 | exact value at least 1e-6 below 2.139803452352976 | 2.7e-5 below: pass | 2.4e-5 below: pass |
| Q1 | verify_poly within 1e-7 of exact | 1.7e-16 (rot. Richardson 3.6e-15): pass | 2.7e-15: pass |
| Q1 | 60- vs 90-digit agreement within 1e-45, same structure | 2.3e-57, same: pass | 4.0e-57, same: pass |
| Q1 | support violation <= 1e-12, height <= 1, radius < 1 | 6.4e-17, 1.0, 0.99494: pass | 3.0e-17, 1.0, 0.99483: pass |
| Q2 | Q0 and Q1 pass, certified upper end >= 1e-6 below the old one, height <= 1 | certificate part passes; **waits on Q0** | certificate part passes; **waits on Q0** |
| P7 | best exact value in [2.13976, 2.13979] | 2.1397761: holds | (best of the two is s0) |
| P7c-a | both runs end below their start | holds | holds |
| P7c-b | if Q1 passes, Q2's certificate width is below 1e-35 | 7.6e-40: holds | 4.0e-40: holds |

The Q1 rows are read from the state files by hand. The job's own `grade` function will make the official call when
it finishes, and the final grade will quote it.

## What happens next

- If Q0 passes, the job's SUMMARY should report Q2 pass. The certified record would then be
  **J_inf <= 2.13977610016534113026 (rounded up: 2.1397762)**, 4.4895e-4 below Lokutsievskiy and Zelikin's
  2.140225047120. The final grade will say so with the job's own numbers.
- If Q0 fails or never finishes, no record is claimed, and the reason is recorded in the final grade.
