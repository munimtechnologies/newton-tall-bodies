# Amendment 3: the first Inspiron runs were killed; rerun at the same commits

Written 2026-11-27 at about 21:30 UTC, before any output of the rerun exists. Made with
AI agents working in the name of MV2 (Munim, Inc.). Licence: Apache-2.0 (code), CC BY 4.0
(text). An addendum written at 23:45 UTC, also before any rerun output exists, follows
the rules section.

## What happened (as reported by the follow-up session; partly inferred)

* The four pre-registered jobs were started at 19:18 UTC on 2026-11-27 on a CPU-only Linux
  machine ("Inspiron") with `setsid nohup` from inside an agent session.
* When that session ended, its processes were stopped with it. Arms 3 and 4
  (newton-conefix-v2, newton-straddle-v1) were killed before they finished, and no
  `exit.txt` was written. Arms 1 and 2 never started. The follow-up session found this at
  about 20:40 UTC and did not start the amendment-2 regrade (`run2.sh`), because it waits for
  the phase-1 exit files.
* What the killed run left: arm 3's unit-test log, its stdout and stderr, and a partial
  `conefix_results.json` (chains up to some n, no cross-checks, no grading block); arm 4's
  stderr only.
* What had been seen when this was written is unchanged from AMENDMENT-2.md. The only result
  number anyone has read is the progress line "n = 32, dJ ≈ -2.4756e-05, ok=True". No interval
  bound, cross-check or grading output has been read.
* In the follow-up session the amendment-2 tests (`test_conefix` at the amendment-2 commit,
  with torch) ran 18 tests, all OK, 0 skipped. That is a smoke run, not the C0' gate; C0' is
  graded from the regrade below.

## Rules, fixed before any rerun output exists

* **Rerun.** All four jobs are rerun once, by `inspiron/run3.sh`, with:
  * the same pinned commits (arm 3 ade9c6a, arm 4 744339e, arm 2 9db7028, arm 1 4ef58af).
    The script refuses to run if a worktree is not at its commit or has tracked changes;
  * the same scripts, arguments and time limits as before. Only the output folder is new
    (`results3/<job>/`, an absolute path);
  * a Python environment that has torch, with `OMP_NUM_THREADS=1`. Arm 1 already sets
    torch to one thread itself. Arms 3 and 4 use torch only in the newton_hull cross-check.
    Arm 2 now also runs on one torch thread, so that the three phase-A jobs share the
    machine's four slow threads;
  * a launch that does not depend on an agent session (a `systemd-run --user` unit).
* **Grading.** PREREG-CONEFIX.md + AMENDMENT-CONEFIX-1.md + AMENDMENT-2.md (arm 3),
  PREREG-STRADDLE.md + AMENDMENT-2.md (arm 4), PREREG-LZ.md (arm 2) and PREREG.md +
  AMENDMENT-1.md (arm 1) apply as written, **to the rerun outputs in `results3/`**.
  * C0'/S0', C3'/S3'/S4' and the reproduction checks come from `crosscheck_amend2.py`, run on
    the rerun outputs (`results3/amend2/`).
  * The headline rule of AMENDMENT-2.md is unchanged. A record is claimed only if C1 (or
    S2/S4), C0' and C3' (or S3'/S4') all pass.
* **The killed run.** Its partial outputs are kept unchanged as a record. They are never
  graded, and never used to pick between runs. `run3.sh` also runs `crosscheck_amend2.py` on
  the partial arm-3 output (`results3/amend2-killed-run/`). That is reported as exploratory
  only.
  * The optimiser stops each start after a fixed wall-clock time (90 s for arm 3, 60 s for
    arm 4). So the two runs need not find the same chains, and a difference between them is
    not a failure. Any rigorous enclosure in the killed run is still a valid bound for its own
    stored body, and is reported as such.
* **If the rerun dies again** before an arm writes `exit.txt`, that arm is reported as not
  run. It is not graded from partial output.
* Nothing else changes.

## Addendum (2026-11-27, about 23:45 UTC, before any rerun output exists)

* **This file was not on GitHub until this commit.** The 21:30 commit did not reach the
  repository, and the relaunch was not started: the session asked to launch it could not
  run `ssh` without an interactive approval. No rerun has started. `results3/` does not exist.
* **More of the killed run has now been read**, in the follow-up session's report. Disclosed
  here in full. These are the last three progress lines of arm 3's stdout, which was last
  written at 19:34:27 UTC:

  ```
  n=  24 dJ=-2.475647903626164e-05 4dJ=-9.902591614504657e-05 ok=True upper=-0.00002475647903410343797045932
  n=  32 dJ=-2.4756457618197478e-05 4dJ=-9.902583047278991e-05 ok=True upper=-0.0000247564576160392534586654
  n=  48 dJ=-2.4756481765591547e-05 4dJ=-9.902592706236619e-05 ok=True upper=-0.00002475648176343337092060052
  ```

  The arm-3 `unittest.txt` of the killed run (torch-less environment) shows 16 run,
  1 failed (`test_interval_encloses_float`, the test bug that AMENDMENT-2.md fixes),
  1 skipped (newton_hull, no torch). The cause of death is a systemd scope stop of the
  agent session at 19:34:47 UTC (seen in `journalctl --user`).
* **None of this changes the rules above.** These numbers are not graded, and no threshold
  or criterion is changed because of them. The rerun is graded exactly as written.
* **Launch route.** `run3.sh` is started as its own transient user unit
  (`systemd-run --user --unit=newton-run3`). The jobs then belong to that unit, not to the
  scope of the session that starts it. If the session's scope is stopped, the unit keeps
  running. The session records the user's Linger setting. A second, separate session checks
  the unit after the first one has ended.
