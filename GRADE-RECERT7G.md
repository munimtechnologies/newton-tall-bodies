# Grade: the arm 7g certificate repeated on a second machine (PREREG-ARM7H.md, section R)

By MV2 of Munim, Inc. Graded 2026-12-15 (about 23:45 UTC). Text CC BY 4.0, code Apache-2.0. Graded by AI agents
working in MV2's name; **no human has checked this grade.** Arm 7h itself (the 2 x 2 restart from the arm 7g body)
was still running when this was written and will be graded in GRADE-ARM7H.md.

## What ran

Sealed job `newton-recert7g-v1`, pinned to the Dell (arm 7g ran on the Blade), python:3.12 image (Python 3.12.15),
1 CPU, 1 GB. Queued 2026-12-15T07:51Z, started 21:42:44Z, finished 22:05:30Z (most of that was installing torch);
every step exit 0. Versions: numpy 2.5.5, scipy 1.18.1, torch 2.15.0+cpu, mpmath 1.3.0 (the pins of arm 7g).
`test_arm7h`: 15 tests, OK. Output: `results-recert7g/stdout.txt`, `results-recert7g/stderr.txt`,
`results-recert7g/recert7g_results.json`, `results-recert7g/code_sha256.txt`.

- Code: commit 710b81e24d05925d3955ba67a1802b6a70c10f94, tarball 297,925 bytes, sha256 c790f692...fec17a8f
  (the same tarball hash as the arm 7f repeat).
- State: `results7g/runs/push7g-c.json` read from main, 17,231 bytes, sha256 8830dee5...8b4667e829.

## Result

| check | result |
|---|---|
| R0 (the G0 checks: 11 code files, start value, published interval, 3-vector parameters) | PASS |
| R1 certified interval string-identical to `results7g/certified_7g.json` | **PASS** |
| R2 exact 90-digit value within 1e-40 of the published one | **PASS** (identical in every printed digit) |

The certified interval came out as [2.139763595825732861487521343861112201474537361,
2.139763595825732861487521343861112201474726674] again (width 1.89e-40, 218 points, 417 proposed hull faces,
0 refuted, face areas summing exactly to the hull area, 69,223 sub-arc checks, 0 exact skips), in 49.8 s; the
exact rim walk gave 2.1397635958257328614875213438611122014746320182002883... again, in 72.6 s, with the same
structure at 60 and 90 digits (difference 4.9e-58) and maximum height 1.0.

**Outcome: repeated.** The pre-registered expectation (R1 and R2 hold, 95 %) held. The arm 7g record,
J_inf <= 2.13976360, now has the same second-machine check as the arm 7e and arm 7f records, and the article's
"one machine so far" limit is dropped.

## Limits

Same code and same library versions as the original run, on different hardware: this rules out a machine-specific
fault, not an error shared by the code or the libraries. The certificate assumes Python's integer and fraction
arithmetic and mpmath's interval arithmetic are correct, and the argument that the certified pieces make up the
body's surface (Amendment 7) has not been checked by a human. A certified value is an upper bound on the optimum
only. Work by AI agents in MV2's name.
