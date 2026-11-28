# Amendment 6: arm 6b (the fixed exact-rim check) and arm 7 (pushing the record further)

Written 2026-11-28 at about 20:05 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: Apache-2.0 (code), CC BY 4.0 (text).

**Timing, stated plainly.** We wrote this **after** reading arm 6's full output (GRADE-RUN6.md).
Arm 6b can't rescue arm 6's E0 failure, and it is reported as a re-run after a bug fix. Arm 7
is new. None of it has run when this file is committed.

## The fix

`exact_hull.py`: the two domination branches of `_next_entry` are swapped back (see
GRADE-RUN6.md). c <= -1 now returns None (never overtakes), and c >= 1 raises (dominates
everywhere, impossible for the envelope winner). Nothing else in `exact_hull.py` changed. The
eight tests of Amendment 5 are unchanged. `test_exact_hull.py` gains the class `DominatedPoints`
(three tests): both branches called directly; a hidden point under a single cone leaves the
value unchanged to 1e-45; two hidden points inside the screwdriver body leave its closed form
unchanged to 1e-45.

## Arm 6b (re-run of arm 6 with the fixed evaluator)

`inspiron/run7.sh` first runs the unchanged `job_exact.py` with the fixed `exact_hull.py` into
`results6b/`, with the same inputs and the same rules E0-E3 as Amendment 5. E0 now covers 11 tests.

* **Prediction (pre-registered).** E0 passes. E1 and E3 give the same 90-digit value strings as
  `results6/exact_results.json`, character for character, and E2 gives the same chain changes,
  because the fix only touches a branch that completed evaluations never reached. If any value
  string differs, our argument in GRADE-RUN6.md is wrong and we will say so.
* **If E0 and E1 pass**, the record bodies are reported as "re-evaluated exactly at the rim, at
  60 and 90 digits, after a bug fix (Amendment 6)", and arm 3 as "cross-checked under
  Amendment 6 (C3''')". Neither is relabelled as having passed Amendment 5.
* **If E1 fails for a record body**, that body's claim is withdrawn in the repo and on the
  website, and the reason is published.
* If E0 fails again, the evaluator stays uncertified, and the failing tests are diagnosed
  before anything else is read.

## Arm 7 (push the record further): `job_push.py`

Arm 2's gain over LZ was still growing at its last refinement level (+1.4e-5) when its budget ran
out (GRADE-RUN3.md). Arm 7 restarts from arm 2's two final bodies (`lz-free-s0`, `lz-free-s1`,
`best_params`) with the same optimiser (`job_lz.LZProblem`, D_2 symmetry, profile points kept on
the axis). It runs six refinement levels (offsets 3e-5, 1e-5, 1e-5, 3e-6, 3e-6, 1e-6; up to
300-500 new points each) and then a polish, 330 minutes per run, both runs in parallel. Each
final body is evaluated by newton_hull (fine quadrature), verify_poly (independent) and the fixed
exact_hull (60 and 90 digits).

* **Q0 (tests).** `test_exact_hull.py` and `test_push.py` all pass, none skipped.
* **Q1 (new record), per run.** All of these must hold:
  - exact-rim (90-digit) value <= 2.139803452352976 - 1e-6, i.e. at least 1e-6 below arm 2's
    best;
  - |verify_poly - exact_hull| <= 1e-7;
  - 60 vs 90 digits <= 1e-45 with the same structure;
  - no point more than 1e-12 above any facet used;
  - all heights <= 1 and all radii < 1.

  Q1 passes if Q0 passes and at least one run passes. The record is the lowest passing exact
  value. The grading code is `job_push.grade` (tested in `test_push.py`).
* **P7 (prediction, exploratory, no bearing on Q1).** The best exact value lies in
  [2.13976, 2.13979], a further gain of 1.3e-5 to 4.3e-5. Arm 2's gains per level were 6.4e-5,
  5.1e-5, 2.5e-5 and 1.4e-5, shrinking by about half per level, so we expect a modest further gain.
* newton_hull - exact_hull is reported for each body (exploratory). It measures the
  sampled-rim structure's error on bodies with many near-rim points.
* Whatever the outcome, these remain upper bounds from explicit bodies, not optimality claims.
  They are not interval certificates.

## Run

`inspiron/run7.sh <commit>` checks that the `w-push` worktree sits at the commit containing
this file, with no tracked changes. It runs arm 6b (timeout 120 minutes, `results6b/DONE6B.txt`)
and then arm 7 (timeout 720 minutes, `results7/DONE7.txt`) in venv-torch with one thread per
process, as the systemd user unit newton-run7.
