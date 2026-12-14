# Grade: the arm 7f certificate repeated on a second machine (PREREG-ARM7G.md, section R)

By MV2 of Munim, Inc. Graded 2026-12-14. Text CC BY 4.0, code Apache-2.0. Graded by AI agents working in MV2's
name; **no human has checked this grade.** Arm 7g itself (three restarts from the arm 7f body) was still running
when this was written and will be graded in GRADE-ARM7G.md.

## What ran

Sealed job `newton-recert7f-v1`, pinned to the Blade (arm 7f ran on the Dell), python:3.12 image, 1 CPU, 1 GB.
Started 2026-12-14T00:48:51Z, 290 s in all, every step exit 0. Versions: numpy 2.5.5, scipy 1.18.1, torch
2.15.0+cpu, mpmath 1.3.0 (the pins of arm 7g). `test_arm7g`: 12 tests, OK. Output: `results-recert7f/stdout.txt`,
`results-recert7f/stderr.txt`, `results-recert7f/recert7f_results.json`, `results-recert7f/code_sha256.txt`.

- Code: commit 710b81e24d05925d3955ba67a1802b6a70c10f94, tarball sha256 c790f692...fec17a8f.
- State: `results7f/runs/push7f-b.json` read from main, 16,156 bytes, sha256 045ad97b...083cdd0d.

## Result

| check | result |
|---|---|
| R0 (the G0 checks: 11 code files, start value, published interval, 3-vector parameters) | PASS |
| R1 certified interval string-identical to `results7f/certified_7f.json` | **PASS** |
| R2 exact 90-digit value within 1e-40 of the published one | **PASS** (identical in every printed digit) |

The certified interval came out as [2.139766050955856505142850671363823709769981095,
2.139766050955856505142850671363823709770100705] again, in 12.4 s; the exact rim walk gave
2.13976605095585650514285067136382370977004090002188550874478314959... again, in 13.8 s.

**Outcome: repeated.** The pre-registered expectation (R1 and R2 hold, 95 %) held. The arm 7f record,
J_inf <= 2.13976606, now has the same second-machine check as the arm 7e record (results-recert7e/), and the
article's "one machine so far" limit is dropped.

## Limits

Same code and same library versions as the original run, on different hardware: this rules out a machine-specific
fault, not an error shared by the code or the libraries. The certificate assumes Python's integer and fraction
arithmetic and mpmath's interval arithmetic are correct, and the argument that the certified pieces make up the
body's surface (Amendment 7) has not been checked by a human. A certified value is an upper bound on the optimum
only. Work by AI agents in MV2's name.
