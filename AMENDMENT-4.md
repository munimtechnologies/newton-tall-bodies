# Amendment 4: the amendment-2 regrade of the rerun hit its 90-minute limit

Written 2026-11-28 at about 08:15 UTC, before any output of the regrade, or any graded output
of the rerun, has been read. Made with AI agents working in the name of MV2 (Munim, Inc.).
Licence: Apache-2.0 (code), CC BY 4.0 (text).

## What has been seen

The AMENDMENT-3 rerun (`inspiron/run3.sh`, systemd user unit newton-run3) started on
Inspiron at 23:37 UTC on 2026-11-27. It finished at 05:23:19 UTC on 2026-11-28. Its
`results3/DONE3.txt` was quoted to MV2's desktop agent as:

    2026-11-28T05:23:19Z
    newton-conefix-v2 exit=0
    newton-straddle-v1 exit=0
    newton-lz-v1 exit=0
    newton-tall-v1 exit=0
    amend2 exit=124
    amend2-killed-run exit=124

Exit code 124 is `timeout`'s code. Both runs of `crosscheck_amend2.py` reached their 90-minute
limit before writing `amend2_results.json`. That script writes its results only at the end.
The likely cause, which has not been checked, is that the regrade shared the machine's four
slow threads with arms 1 and 2 (which ran three to four processes at the time). Its
newton_hull checks and the two test suites are the slow parts.

Apart from these exit lines, and the progress lines disclosed in AMENDMENT-3.md and
AMENDMENT-2.md, **nothing from `results3/` has been read**. That covers every job's
stdout, grading block and results file, and anything the timed-out regrades left behind.

## Rules, fixed now

* **The regrade is rerun once, unchanged**, on the same inputs:
  `results3/newton-conefix-v2/conefix_results.json` and
  `results3/newton-straddle-v1/straddle_results.json`.
  * It uses the same `crosscheck_amend2.py` and the same test files: the `w-amend2` worktree,
    at the commit it was at for run 3, with no tracked changes. `inspiron/run4.sh` records the
    commit and refuses to run if there are tracked changes.
  * It uses the same Python environment (venv-torch) with one thread.
  * The only changes are the time limit, **900 minutes**, and a driver,
    `crosscheck_staged.py`. The driver calls the script's own functions (`run_suite`,
    `apex_diagnosis`, `conefix_part`, `straddle_part`) in the same order, and builds the
    same `grading` block. It also saves the results file after every stage, and logs the
    start, end and duration of every cross-check and enclosure call. Each call's result also
    goes to `progress.jsonl`, so a second timeout still leaves a record. The functions,
    inputs and tolerances are untouched.
  * It runs as its own user unit (newton-run4), with no other job of this study running.
* **Grading.** C0', S0', C3', S3', S4' and the reproduction checks come from this run's
  `results4/amend2-long/amend2_results.json`. Everything else is as in AMENDMENT-2.md and
  AMENDMENT-3.md:
  * arm 3: PREREG-CONEFIX.md + AMENDMENT-CONEFIX-1.md;
  * arm 4: PREREG-STRADDLE.md;
  * arm 2: PREREG-LZ.md;
  * arm 1: PREREG.md + AMENDMENT-1.md;
  * all on the run-3 outputs in `results3/`.
* **One stricter rule, added now.** The jobs ran their own cross-checks in the run-3
  environment, which had torch. These are `C3_independent_checks`,
  `S3_straddle_cross_checks`, and the `newton_hull_ok` / `verify_poly_ok` flags of
  `S4_combined`. They use the same functions on the same inputs as the regrade. If any of
  them disagrees with C3', S3' or S4', the disagreement is reported, and no record is claimed
  from that arm.
* **Headline** (unchanged from AMENDMENT-2.md and PREREG-STRADDLE.md):
  * Arm 3 record: C1, C0' and C3' all pass. C2 is reported as the size criterion.
  * Arm 4 record: either S0', S2 and S3' (straddle alone), or S0', S4 and S4' (combined).
  * If a reproduction check finds a stored value that differs, C1, S2 or S4 is graded on the
    recomputed value.
  * A record also needs a fresh scoop check, and no human expert has checked any of this.
* **Grader.** `grade_run3.py` applies these rules mechanically. It writes
  `results4/grade_run3.json` and prints a short table ending in a one-line SUMMARY.
  `inspiron/run4.sh` runs it right after the regrade.
* **If the regrade times out again**, C0'/S0'/C3'/S3'/S4' are graded from what
  `progress.jsonl` and the per-stage saves hold. A gate whose checks did not all complete
  fails, and the headline is not claimed.
* The killed first run's partial outputs and `results3/amend2-killed-run/` stay an
  exploratory record. They are not regraded.
* Nothing else changes.
