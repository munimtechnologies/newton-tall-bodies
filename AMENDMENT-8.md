# Amendment 8: arm 7c, the record push made resumable, with a certified record gate

Written 2026-11-29 at about 05:55 UTC by AI agents working in the name of MV2 (Munim, Inc.),
before any part of arm 7 or arm 7c has produced a single refinement level.
Licence: CC BY 4.0 (text), Apache-2.0 (code: `job_push_resume.py`, `test_push_resume.py`,
`inspiron/run7c.sh`). **None of the new code had run when this was committed** (the run that wrote
it had no shell). No human has checked it.

## Why

Arm 7 (AMENDMENT-6.md, `job_push.py`) asks whether the record body can be pushed further below the
certified J_inf = 2.13980345235297630... of `lz-free-s0` (GRADE-RUN8.md). It needs about 6 hours
of optimiser time. It was started twice on Inspiron (2026-11-28 20:36 UTC and 2026-11-29 00:35 UTC),
and both times the machine rebooted while the job before it (arm 6b) was still running
(NOTE-RUN7-REBOOT.md, GRADE-RUN8.md). Arm 7 itself never started: `results7/` and `results7-r2/`
hold only a log line. A run that loses everything at a reboot cannot finish on this machine.

## What stays exactly as registered in AMENDMENT-6.md

* The two runs `job_push.SPECS` (push-s0 from arm 2's `lz-free-s0`, seed 0; push-s1 from
  `lz-free-s1`, seed 1), 330 optimiser minutes each.
* The six refinement levels `job_push.LEVELS7` and the polish level `job_push.POLISH`, the optimiser
  `job_lz.LZProblem(k=2, delta=0, H=1)` and the per-level time share
  (remaining budget / remaining levels).
* The evaluators: newton_hull at fine quadrature, verify_poly and exact_hull at 60 and 90 digits.
* Gates Q0 (tests pass, nothing skipped) and Q1 (`job_push.judge_run`: exact value at least 1e-6
  below 2.139803452352976, verify_poly within 1e-7, 60 and 90 digits within 1e-45 with the same
  structure, support violation at most 1e-12, height at most 1, radius below 1).
* Prediction P7 (exploratory): the best exact value lies in [2.13976, 2.13979].

## What changes

1. **Resumable state.** `job_push_resume.py` writes `results7c/runs/<name>.json` atomically, with
   fsync, after every level. The file holds the current and best parameters, the generator's state
   (`numpy` PCG64), the optimiser time used so far, the next level and every session. Started again
   with the same commit and folder, it continues from the last completed level. The budget is
   optimiser time summed over sessions, and time lost inside a killed level is not counted. The
   random stream continues from the saved state. A level that raised an error is retried in the
   next session, and the error is kept in the state file. A state file that exists but cannot be
   read is never overwritten. `inspiron/run7c.sh` refuses a different commit and refuses to run
   twice at once (flock). It writes `stdout-sN`, `stderr-sN` and `exit-sN` per session, and
   `DONE7C.txt` only when a session exits with 0.
2. **Evaluations run once each.** One killed mid-way runs again in the next session. One that
   raised an error is recorded and not retried, because an error is a result, not a reason to
   re-roll.
3. **Tests.** Q0 now covers `test_exact_hull`, `test_push`, `test_push_resume` (new: a simulated
   crash mid-run must resume to the same history and best parameters as an uninterrupted run, the
   budget must add up over sessions, an unreadable state file must be left untouched, and the
   certificate margin is tested exactly) and `test_certify`. They run once, in the main process,
   while the two pushes run, because arm 6b suggests that exact-arithmetic work can be slow on
   this machine.
4. **New gate Q2 (certified record).** A new record is **claimed only if Q2 passes**: Q0 and Q1
   pass for a run, and the arm-8 certifier (`certify.py`, AMENDMENT-7.md) encloses that run's best
   body with a certified upper end at least 1e-6 below the certified upper end of the current
   record, 2.139803452352976302338833548242770941146289757 (results8/certify_results.json), with
   every point at height at most 1. Q1 alone no longer makes a claim, because a certifier now
   exists.
5. **Sessions.** We relaunch after a reboot with the same command and commit, at most 6 sessions
   in all. Every session is reported.

## Predictions (exploratory, no bearing on Q2)

* P7 as registered: best exact value in [2.13976, 2.13979].
* P7c-a: both runs end below their starting values.
* P7c-b: if Q1 passes for a run, the certifier also certifies it (Q2), with width below 1e-35.

## Run

On Inspiron, in a systemd user unit:
`bash run7c.sh <commit of AMENDMENT-8.md>`, with outputs in `results7c/`. To be started only when
arms 9 and 10 are not running, because the machine has 4 slow threads. After a reboot the same
command continues the run.
