# Launch record of the AMENDMENT-3 rerun (written before any graded output was read)

Written 2026-11-28 at about 00:45 UTC. Made with AI agents working in the name of MV2
(Munim, Inc.). Text CC BY 4.0.

## Where it ran and how it was started

* **Machine:** "Inspiron", a CPU-only Linux laptop (Ubuntu 26.04, Python 3.14.4, numpy 2.5.5,
  scipy 1.18.1, mpmath 1.3.0, torch 2.15.0+cpu).
* **Started:** 2026-11-27 at 23:37:11 UTC, as its own transient user unit, so it does not
  share the scope of the session that started it. That shared scope is what killed the first
  run.

  ```
  systemd-run --user --unit=newton-run3 --collect --working-directory=$B bash $B/run3.sh
  ```

  The unit's invocation ID is c504738e2c594071a099d28e8892ef74.
* **Launcher:** `inspiron/run3.sh` from origin/main at bd7c0641af7ae04a64302a978d182c09e5b199ee
  (AMENDMENT-3 with its addendum).
* **Pinned worktrees:** these were checked by the script, and all had `tracked_changes=[]`.
  * arm 3: ade9c6a
  * arm 4: 744339e
  * arm 2: 9db7028
  * arm 1: 4ef58af
  * amendment-2 regrade: 74a4d11
* **cgroup:** every job process is in `.../user@1000.service/app.slice/newton-run3.service`.
  Linger is off for the user. If every login session ended, the user manager could still
  stop the unit. We have asked for linger to be enabled.

## What has been seen so far (2026-11-27, 23:47 UTC status check)

* **Arms 2, 3 and 4 were running.** None had written exit.txt.
* **Arm 3's unit tests:** 16 ran and 1 failed. The failure was
  `AssertionError: -7.511473398903572e-07 not greater than or equal to -7.511473398903555e-07`.
  These are exactly the numbers that AMENDMENT-2.md diagnosed as a test bug. The test compares
  values at the decimal apex and the binary apex. So the diagnosis reproduced on the rerun, as
  predicted. The graded test gate is C0', computed by `crosscheck_amend2.py` in phase B.
* **Arm-3 progress lines up to n = 16:** dJ is about -2.47565e-05 per conical part, with
  `ok=True`. This agrees with the killed run's disclosed values, to about 2e-11.
* **Arm 4:** no output has been seen.

Nothing in this file changes a threshold or a criterion.
