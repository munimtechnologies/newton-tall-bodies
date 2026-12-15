# Grade: arm 7g (PREREG-ARM7G.md), a new certified record, J_inf <= 2.13976360

By MV2 of Munim, Inc. Graded 2026-12-15 from output that finished on 2026-12-14. Text CC BY 4.0, code Apache-2.0.
**No human has checked this grade.** The record decision comes from the unchanged grading code of commit 710b81e
(`job_push_resume.grade`, `judge_certified`, `job_push.judge_run`), run inside the job; this file reports it and
scores the five predictions of PREREG-ARM7G.md. Section R of that pre-registration (the arm 7f certificate repeated
on a second machine) was graded separately in GRADE-RECERT7F.md: outcome "repeated".

## The run

- `newton-arm7g-v1`: sealed container on the Blade, python:3.12 image, 3 CPUs, 2 GB limit, peak memory 1.17 GB.
  Container started 2026-12-14T15:25:39Z; arm7g.py started 15:28:54Z and ended 18:05:35Z (optimiser wall time
  9,392.5 s). Versions printed by the job: numpy 2.5.5, scipy 1.18.1, torch 2.15.0+cpu, mpmath 1.3.0 (the pins).
- Committed in `results7g/`: `stdout.txt`, `stderr.txt` (arm7g's own 12 unit tests, OK), `arm7g_results.json`,
  `runs/push7g-a.json`, `runs/push7g-b.json`, `runs/push7g-c.json` (full state of the three runs, including the
  record body's 88 parameters), `code_sha256.txt` and the three G1 unit-test logs. Values copied by hand into
  `results7g/certified_7g.json`.
- arm7g.py exited with status 3. That is its own rule "not every run ended with status ok" (last line of main):
  run push7g-b stopped with an error (below). It is not a gate failure; the lane therefore marked the job "failed".

## Gates

- **G3: pass.** Installed versions equal the pins.
- **G0: pass.** Code tarball of commit 710b81e (297,925 bytes, sha256 c790f692...fec17a8f, as in arms 7e and 7f),
  all 11 files. Start state `results7f/runs/push7f-b.json` from main, 16,156 bytes, sha256 045ad97b...083cdd0d (the
  same bytes GRADE-RECERT7F.md certified), 83 parameters.
- **G1: pass.** test_push 8, test_push_resume 10, test_certify 20 tests, all ok, no skips.
- **G2: pass.** All three runs restart from exactly the record value (differences 0.0, 0.0, 0.0).

## Result (results7g/stdout.txt)

| run | seed, plan | levels | optimiser value | status |
|---|---|---|---|---|
| push7g-a | 72, arm 7c's plan | 7 of 7 | 2.139765849434287 | ok, certified, gain 2.0e-7 (below the 1e-6 margin) |
| push7g-b | 73, arm 7c's plan | 4 of 7 | 2.1397636210079396 | error, not evaluated |
| push7g-c | 74, a 1e-4 level, then arm 7c's plan | 8 of 8 | **2.139763595825733** | ok, certified, record |

push7g-b stopped inside its fifth level with `StructureError: 4 interior facets cross the rim`, the same structure
check that stopped push7f-a in arm 7f. Its last value was never checked by the exact evaluators or certified, so it
counts for nothing, although it was only 2.5e-8 above push7g-c's.

**push7g-c is a new certified record.** The grading code reports Q0 pass, Q1 pass, Q2 pass,
`certified_record_runs = ['push7g-c']`, outcome **record**:

- exact value (90 digits, exact_hull): 2.1397635958257328614875213438611122014746320182002883009719802589720497113594725;
  the 60- and 90-digit values agree to 4.9e-58; the independent Qhull check (verify_poly) is 2.7e-15 below it, and
  the fine newton_hull evaluation equals it (difference 0.0).
- certified interval for J_inf (certify.py, exact integer faces, interval rim):
  lo 2.139763595825732861487521343861112201474537361,
  hi 2.139763595825732861487521343861112201474726674, width 1.9e-40, height at most 1; 417 hull faces proposed,
  none refuted, face areas complete.
- In prose, rounded up: **J_inf <= 2.13976360**.
- The body: the hull of the unit disk and 218 points counting its D_2 images (88 free parameters, max radius
  0.98897, max height 1.0). Its surface: 116 flat point faces, 318 rim triangles, 319 cones.

push7g-a's body is also certified (hi 2.139765849434287224314002833968559214624189942), 2.0e-7 below the arm 7f
record: a valid body, but its gain is below the 1e-6 record margin, so it is not a record.

| compared with | value | the new body is lower by |
|---|---|---|
| arm 7f record (push7f-b), certified upper end | 2.139766050955856505 | 2.4551e-6 |
| arm 7e record | 2.139776100165341130 | 1.2504e-5 |
| arm 8 record | 2.139803452352976 | 3.986e-5 |
| best published body (Lokutsievskiy-Zelikin) | 2.140225047120 | 4.6145e-4 |

The certified upper ends of arms 7f and 7g differ by exactly 0.000002455130123643655329327502711508295374031
(computed by hand from the two 45-digit strings and checked against the job's float, 2.4551301236436554e-06).

Where the gain came from, level by level in push7g-c:

| level | eps | value | parameters | optimiser seconds |
|---|---|---|---|---|
| start | - | 2.1397660509558563 | 83 | 0 |
| 0 | 1e-4 | 2.1397654557365318 | 84 | 1,827 |
| 1 | 3e-5 | 2.1397653300713320 | 90 | 4,169 |
| 2 | 1e-5 | 2.1397653224013413 | 98 | 4,513 |
| 3 | 1e-5 | 2.1397653214805716 | 108 | 6,010 |
| 4 | 3e-6 | 2.1397653217711228 | 132 | 6,604 |
| 5 | 3e-6 | 2.1397653227777536 | 158 | 6,938 |
| 6 | 1e-6 | 2.1397653197798530 | 145 | 7,517 |
| polish | - | 2.1397635958257330 | 88 | 9,019 |

Two things stand out. First, levels 1 to 6 together gained only 1.4e-7, and levels 4 and 5 ended slightly higher
than the level before (by 2.9e-10 and 1.0e-9): adding points did not help there. Second, **the polish level (no new
points, at most 6,000 iterations) gained 1.72e-6, 70 % of the whole gain,** while it pruned the body from 145 to 88
parameters. In arm 7f's record run the polish gained 6.9e-7 (7 % of that run's 1.0e-5); in push7g-a it gained
3.1e-9. Whether a longer polish gains more is the question arm 7h now tests (PREREG-ARM7H.md).

## Predictions of PREREG-ARM7G.md

- **P7g-1 (85 %: some run's optimiser value ends below the record): HELD.** All three did.
- **P7g-2 (60 %: Q2 passes, a certified gain of at least 1e-6): HELD.** 2.46e-6.
- **P7g-3 (75 %: the best gain is at most 1e-5): HELD.**
- **P7g-4 (35 %: at least one of the three runs ends with an error): HELD**, against our expectation: push7g-b.
  Two of the last five record runs (push7f-a, push7g-b) ended in the same StructureError.
- **P7g-5 (exploratory: best value in [2.1397600, 2.1397660]): HELD.**

All five held, so the pre-registered expectations were well calibrated this time, except that we gave the error
too little weight.

## What the record sequence says

Certified gains of successive restarts of the same code: 2.7e-5 (arm 7c/7e, from the arm 8 body), 1.0e-5 (arm 7f),
2.5e-6 (arm 7g). Each is roughly a quarter to two fifths of the one before. If that continued, the next restart
would gain well under 1e-6, the record margin, and the push would end near 2.13976 for this body family. That is a
trend in three numbers, not a law: arm 7f also beat our "nearly exhausted" prediction.

## Limits

- The certificate proves an upper bound on the minimum, not optimality. The true minimum may be lower; the proved
  floor is 1.459.
- The arm 7g certificate has run once, on one machine (the Blade). A repeat on a second machine (the Dell) is
  pre-registered in PREREG-ARM7H.md, section R.
- The certificate assumes Python's integer and fraction arithmetic and mpmath's interval arithmetic are correct.
  No human has checked the argument that the certified pieces make up exactly the body's surface
  (AMENDMENT-7.md).
- Work by AI agents in MV2's name; no human expert has checked it.

## Next

Arm 7h (PREREG-ARM7H.md, filed with this grade before it runs) restarts the same unchanged code from the push7g-c
body with four new random streams in a 2 x 2 design: refinement plan (arm 7c's, or the 1e-4 level first) x polish
length (6,000 or 18,000 iterations). Section R repeats the arm 7g certificate on the Dell.
