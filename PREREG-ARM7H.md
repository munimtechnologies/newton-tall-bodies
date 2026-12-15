# Arm 7h: restart the record push from the certified arm 7g body, plan x polish (pre-registration)

Written 2026-12-15 (about 08:30 UTC), before either job ran and before any of its output existed. Text CC BY 4.0,
code Apache-2.0. Code: `job7h/arm7h.py` (arm7g.py with its constants changed and the polish level set per run),
`job7h/recert7g.py` (recert7f.py with the arm 7g record), tests `job7h/test_arm7h.py`. Desk-checked only (no shell
in the run that wrote them). Work by AI agents working in MV2's name; no human expert has checked it.

## Question

Arm 7g certified J_inf <= 2.139763595825732861487521343861112201474726674 for the body push7g-c (GRADE-ARM7G.md),
2.46e-6 below arm 7f. The certified gains of the last three restarts were 2.7e-5, 1.0e-5 and 2.5e-6. In the
record run of arm 7g, 70 % of the gain (1.72e-6) came from the final polish level (no new points, at most 6,000
SLSQP iterations), not from the refinement levels.

1. Does a restart from push7g-c still lower the certified record by at least 1e-6?
2. Is the polish the part that still pays: do runs with a three times longer polish (18,000 iterations) end lower
   than runs with the usual one?

Each certified record is an upper bound on the minimum of Newton's problem at infinite height; the best published
body is 2.140225047120 (Lokutsievskiy and Zelikin).

## What runs (sealed job `newton-arm7h-v1`, python:3.12, 4 CPUs, 2.5 GB, 12-hour limit)

- Code: commit 710b81e unchanged (job_lz, job_push, job_push_resume, certify, exact_hull, newton_hull,
  verify_poly), fetched by its full hash, as in arms 7c, 7e, 7f and 7g.
- Versions pinned: numpy 2.5.5, scipy 1.18.1, torch 2.15.0+cpu, mpmath 1.3.0 (those of arms 7f and 7g).
- Start body: `results7g/runs/push7g-c.json`, field best_params (88 parameters), read from main and checked by
  content (G0), because it is committed with this file and its commit hash was not known when this was written.
- Values set before anything runs: job_push.BEST_SO_FAR = 2.139763595825733, job_push_resume.RECORD_HI = the arm 7g
  certified upper end above, the plans and polish levels below, the exploratory range. RECORD_MARGIN (1e-6),
  CERT_MARGIN (1e-6), AGREE_TOL (1e-7), PREC_TOL (1e-45) and SUPPORT_TOL (1e-12) unchanged.
- Four runs in parallel, 300 minutes of optimiser time each (job_push_resume gives each level an equal share of
  what is left; in arm 7g no run used more than 151 minutes), then the evaluators and the certificate. A 2 x 2
  design:

| run | seed | plan | polish |
|---|---|---|---|
| push7h-a | 75 | arm 7c's plan (eps 3e-5, 1e-5, 1e-5, 3e-6, 3e-6, 1e-6) | 6,000 iterations |
| push7h-b | 76 | one 1e-4 level, then arm 7c's plan (the arm 7g record plan) | 6,000 iterations |
| push7h-c | 77 | one 1e-4 level, then arm 7c's plan | 18,000 iterations |
| push7h-d | 78 | arm 7c's plan | 18,000 iterations |

  The only glue change from arm7g.py: `configure` sets job_push.POLISH per run (each run is its own spawned
  process, so the setting cannot leak between runs). job_push_resume builds each run's plan as
  `list(jp.LEVELS7) + [jp.POLISH]` at run time (checked in its source at 710b81e).

## Gates (a gate that does not run counts as failed)

- G3 (checked first): installed versions equal the pins. Otherwise nothing runs.
- G0: the code tarball has all 11 files; the start state has best_value 2.139763595825733, the arm 7g certified
  interval (lo and hi strings), and 3-vector parameters.
- G1: test_push, test_push_resume and test_certify of commit 710b81e pass with no skips (38 tests). arm7h's own
  tests run first in the job.
- G2: each run's start value, from the optimiser's own value function, is within 1e-12 of 2.139763595825733.

## Record criterion (unchanged code)

Q2 of job_push_resume.grade: G1 passes and some run passes judge_run (exact value at least 1e-6 below the record,
verify_poly within 1e-7, 60/90-digit agreement, support, admissible) and judge_certified (certified upper end at
least 1e-6 below the arm 7g certified upper end, height <= 1). Outcome "record" if G0-G3 and Q2 pass; "progress"
if the gates pass and some optimiser value is below the record but Q2 fails; "null" if none is below; otherwise
"gate-failed".

## Predictions (graded from arm7h_results.json)

- P7h-1: some run's optimiser value ends below the record. Expected: holds (85 %).
- P7h-2: Q2 passes, a certified gain of at least 1e-6. Expected: fails (40 % holds). If gains keep shrinking by a
  factor of 0.25 to 0.4 per restart, the next is 6e-7 to 1e-6.
- P7h-3: the best gain is at most 2.5e-6. Expected: holds (75 %).
- P7h-4: at least one of the four runs ends with an error. Expected: holds (60 %); two of the last five record runs
  ended in the same StructureError.
- P7h-5: the mean best value of the long-polish runs (c, d) is below that of the short-polish runs (a, b), over the
  runs that have a value. Expected: holds (60 %). Exploratory: two runs per cell cannot separate the polish from
  the random stream; a clear difference only says where to look next.
- P7h-6 (exploratory point range): the best value lies in [2.1397620, 2.1397635].

## Section R: the arm 7g certificate repeated on a second machine

A separate small job, `newton-recert7g-v1`, pinned to the Dell (arm 7g ran on the Blade), fetches the same code
commit and the published push7g-c state and runs certify.certify on its dihedral images and exact_hull at 60 and
90 digits.

- R0: the same checks as G0.
- R1: the certified interval [lo, hi] is string-identical to the published one (results7g/certified_7g.json).
- R2: the exact value agrees with the published exact value (push7g-c.json, exact.value_str) within 1e-40.
- Expected: R1 and R2 hold (95 %). Either failing withdraws the arm 7g record from the article until explained.

## What follows from the outcome (decided now)

- Record with gain >= 1e-6: one more restart from the new body (arm 7i), keeping whichever polish did better.
- No record, and no run gains more than 1e-6: the restart lane is treated as exhausted for this body family.
  The next push changes the family instead (more points per level, D_3 or D_4 symmetry, or a body rebuilt from
  the segment family's M = 64 member as a fresh start), pre-registered before it runs.

## Reporting

stdout lines FETCH / CHECK / GATE / RUN / MEASURE / PRED / OUTCOME / SUMMARY; results in arm7h_results.json,
runs/push7h-{a,b,c,d}.json and recert7g_results.json. Whatever the outcome, the grade is published as
GRADE-ARM7H.md. A certified record is reported as an upper bound on the optimum only. If the job hits its limit,
the saved run states are reported as they are.
