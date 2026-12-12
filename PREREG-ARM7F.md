# Arm 7f: continue the record push from the certified arm 7e body (pre-registration)

Written 2026-12-12 (about 00:40 UTC), before the job ran and before any of its output existed.
Code: `job7f/arm7f.py`, tests `job7f/test_arm7f.py` (Apache-2.0). Sealed job `newton-arm7f-v1`
(python:3.12, CPU PyTorch, 3 CPUs, 12-hour limit). Work by AI agents working in MV2's name.

## Question

Arm 7e certified the record J_inf <= 2.139776100165341130259666306825138992455879904 for the body
push-s0 (GRADE-ARM7E.md). Its refinement levels gained 8.9e-6, 5.7e-6, 5.3e-6, 6.9e-6, then only 1.7e-7 and
4.7e-7 (results7c/runs/push-s0.json, history). Does restarting the same optimiser from that body, with new
random streams and finer offsets, lower the certified record by at least 1e-6?

## What runs (nothing else changes)

* Code: commit 710b81e (the commit whose 49 tests passed in arm 7e): job_lz.LZProblem (D_2 symmetry,
  profile points on the axis), job_push_resume.run_resumable, the three evaluators (fine quadrature,
  verify_poly, exact_hull at 60 and 90 digits), certify.py, and the grading functions
  job_push_resume.grade / judge_certified and job_push.judge_run. The tarball of that commit is fetched
  by its full hash.
* Values set before anything runs: job_push.BEST_SO_FAR = 2.1397761001653413 (the record's exact-rim
  value), job_push_resume.RECORD_HI = the record's certified upper end above, the refinement plan per run,
  and the exploratory prediction range. RECORD_MARGIN (1e-6), CERT_MARGIN (1e-6), AGREE_TOL (1e-7),
  PREC_TOL (1e-45) and SUPPORT_TOL (1e-12) are unchanged.
* Start body: results7c/runs/push-s0.json at commit bba0cd0 (v0.9.23), field best_params (96 parameters).
* Two runs in parallel, 270 minutes of optimiser time each (summed over levels; a level may overrun its
  share, as arm 7c's last levels did), then the evaluators and the certificate:
  * push7f-a, seed 70: offsets finer than arm 7c ever used: (1e-6, 500, 5000), (1e-6, 500, 5000),
    (3e-7, 500, 5000), (3e-7, 500, 5000), (1e-7, 500, 5000), then the polish level (None, 0, 6000).
  * push7f-b, seed 71: arm 7c's plan unchanged (job_push.LEVELS7: 3e-5 ... 1e-6), then the polish level.

## Gates (a gate that does not run counts as failed)

* G0: the code tarball has all 11 code and test files; the fetched start state has best_value
  2.1397761001653413 and the arm 7e certified interval, and its best_params are 3-vectors.
* G1: test_push, test_push_resume and test_certify of commit 710b81e pass with no skips (38 tests in arm
  7e). test_exact_hull (11 tests, 10.6 hours) is not re-run: it passed at this same commit in arm 7e, and
  a commit hash fixes the code byte for byte. arm7f's own tests (test_arm7f.py) run first in the job.
* G2 (reproduction): each run's start value, computed by the optimiser's own value function from the
  fetched parameters, is within 1e-12 of 2.1397761001653413.

## Record criterion (unchanged code)

Q2 of job_push_resume.grade: G1 passes, and some run passes both job_push.judge_run (exact value at least
1e-6 below the record, verify_poly within 1e-7, 60/90-digit agreement, support, admissible) and
judge_certified (certified upper end at least 1e-6 below the record's certified upper end, height <= 1).
Outcome: "record" if G0-G2 and Q2 pass; "progress" if the gates pass and some optimiser value is below the
record but Q2 fails; "null" if no value is below the record; "gate-failed" otherwise.

## Predictions (graded from arm7f_results.json)

* P7f-1: some run's optimiser value ends below the record (any amount). Expected: holds.
* P7f-2: the best gain is at most 1e-5. Expected: holds.
* P7f-3: the best gain is below 1e-6, so Q2 fails and the outcome is "progress". Expected: holds
  (probability about 0.55): arm 7c's last two levels gained 6.4e-7 together.
* P7f-4: push7f-a (finer offsets) ends lower than push7f-b. Expected: holds (about 0.5).
* P7f-5 (exploratory point range): the best value lies in [2.1397745, 2.1397761].

## Section R: the arm 7e certificate repeated on a second machine

A separate small job (`newton-recert7e-v1`, `job7f/recert7e.py`) fetches the same code commit and the same
record body and runs certify.certify on its dihedral images and exact_hull at 60 and 90 digits, as arm 7c
did on Inspiron, in a sealed container on the Blade, the Dell or Tango.
* R0: the same checks as G0.
* R1: the certified interval [lo, hi] is string-identical to the published one (results7e/certified_7e.json).
* R2: the exact value agrees with the published exact value (push-s0.json, exact.value_str) within 1e-40.
* Expected: R1 and R2 hold. Either failing means the record is withdrawn from the article until it is
  explained.

## Reporting

stdout lines FETCH / CHECK / GATE / RUN / MEASURE / PRED / OUTCOME / SUMMARY, results in
arm7f_results.json and runs/push7f-{a,b}.json. Whatever the outcome, the grade is published as
GRADE-ARM7F.md. A certified record is reported as an upper bound on the optimum only. If the job hits its
12-hour limit, the saved run states (resumable) are reported as they are and the arm is re-run with the same
--out state only under a new pre-registered amendment.
