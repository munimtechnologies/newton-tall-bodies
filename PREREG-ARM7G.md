# Arm 7g: restart the record push from the certified arm 7f body (pre-registration)

Written 2026-12-13 (about 17:00 UTC), before either job ran and before any of its output existed. Text CC BY 4.0,
code Apache-2.0. Code: `job7g/arm7g.py` (arm7f.py with its constants changed and a version gate added),
`job7g/recert7f.py` (recert7e.py with the arm 7f record), tests `job7g/test_arm7g.py`. Desk-checked only (no
shell in the run that wrote them). Work by AI agents working in MV2's name; no human expert has checked it.

## Question

Arm 7f certified J_inf <= 2.139766050955856505142850671363823709770100705 for the body push7f-b
(GRADE-ARM7F.md), 1.0e-5 below arm 7e, after we had predicted that the push was nearly exhausted. Does a restart of
the same unchanged optimiser from push7f-b, with three new random streams, lower the certified record by at
least 1e-6 again? Each certified record is an upper bound on the minimum of Newton's problem at infinite height;
the best published body is 2.140225047120 (Lokutsievskiy and Zelikin).

## What runs (sealed job `newton-arm7g-v1`, python:3.12, 3 CPUs, 2 GB, 12-hour limit)

- Code: commit 710b81e unchanged (job_lz, job_push, job_push_resume, certify, exact_hull, newton_hull,
  verify_poly), fetched by its full hash, exactly as in arms 7c, 7e and 7f.
- Versions pinned to those that produced the arm 7f record: numpy 2.5.5, scipy 1.18.1, torch 2.15.0+cpu,
  mpmath 1.3.0.
- Start body: `results7f/runs/push7f-b.json`, field best_params (83 parameters), read from main. It is committed
  with this file and its commit hash was not known when this was written, so G0 checks it by content.
- Values set before anything runs: job_push.BEST_SO_FAR = 2.1397660509558563, job_push_resume.RECORD_HI = the
  arm 7f certified upper end above, the plans below, and the exploratory range. RECORD_MARGIN (1e-6),
  CERT_MARGIN (1e-6), AGREE_TOL (1e-7), PREC_TOL (1e-45) and SUPPORT_TOL (1e-12) unchanged.
- Three runs in parallel, 300 minutes of optimiser time each (summed over levels; a level may overrun), then the
  evaluators and the certificate:
  - push7g-a, seed 72, and push7g-b, seed 73: arm 7c's plan (eps 3e-5, 1e-5, 1e-5, 3e-6, 3e-6, 1e-6), then polish.
    This is the plan of the arm 7f record run.
  - push7g-c, seed 74: one coarser level (eps 1e-4, 300 new points, 3000 iterations) first, then the same plan.
  - Arm 7f's finer offsets (1e-6 to 1e-7) are not repeated: that run ended in a structure error.

## Gates (a gate that does not run counts as failed)

- G3 (checked first): the installed versions equal the pins. Otherwise nothing runs.
- G0: the code tarball has all 11 files; the start state has best_value 2.1397660509558563, the arm 7f certified
  interval (lo and hi strings), and 3-vector parameters.
- G1: test_push, test_push_resume and test_certify of commit 710b81e pass with no skips (38 tests). arm7g's own
  tests run first in the job.
- G2: each run's start value, from the optimiser's own value function, is within 1e-12 of 2.1397660509558563.

## Record criterion (unchanged code)

Q2 of job_push_resume.grade: G1 passes and some run passes judge_run (exact value at least 1e-6 below the record,
verify_poly within 1e-7, 60/90-digit agreement, support, admissible) and judge_certified (certified upper end at
least 1e-6 below the arm 7f certified upper end, height <= 1). Outcome "record" if G0-G3 and Q2 pass; "progress"
if the gates pass and some optimiser value is below the record but Q2 fails; "null" if none is below; otherwise
"gate-failed".

## Predictions (graded from arm7g_results.json)

- P7g-1: some run's optimiser value ends below the record. Expected: holds (85 %).
- P7g-2: Q2 passes, a certified gain of at least 1e-6. Expected: holds (60 %). Arm 7c gained 2.7e-5 from the arm 8
  body, arm 7f 1.0e-5 from the arm 7e body.
- P7g-3: the best gain is at most 1e-5. Expected: holds (75 %).
- P7g-4: at least one of the three runs ends with an error (arm 7f lost one of two). Expected: fails (35 % holds).
- P7g-5 (exploratory point range): the best value lies in [2.1397600, 2.1397660].

## Section R: the arm 7f certificate repeated on a second machine

A separate small job, `newton-recert7f-v1` (pinned to the Blade; arm 7f ran on the Dell), fetches the same code
commit and the published push7f-b state and runs certify.certify on its dihedral images and exact_hull at 60 and 90
digits.

- R0: the same checks as G0.
- R1: the certified interval [lo, hi] is string-identical to the published one (results7f/certified_7f.json).
- R2: the exact value agrees with the published exact value (push7f-b.json, exact.value_str) within 1e-40.
- Expected: R1 and R2 hold (95 %). Either failing withdraws the arm 7f record from the article until explained.

## Reporting

stdout lines FETCH / CHECK / GATE / RUN / MEASURE / PRED / OUTCOME / SUMMARY; results in arm7g_results.json,
runs/push7g-{a,b,c}.json and recert7f_results.json. Whatever the outcome, the grade is published as
GRADE-ARM7G.md. A certified record is reported as an upper bound on the optimum only. If the job hits its limit,
the saved run states are reported as they are.
