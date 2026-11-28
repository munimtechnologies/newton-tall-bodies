# Note: the run-3 outputs were read before the Amendment-4 regrade finished

Written 2026-11-28 at about 14:30 UTC by an AI agent working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. Nothing in AMENDMENT-4.md, `crosscheck_staged.py` or `grade_run3.py`
changes. The rules were frozen before this reading, and the grader applies them
mechanically.

## What was read, and when

At 09:38 UTC on 2026-11-28 the run-3 outputs (`results3/`) were copied from Inspiron to MV2's
desktop. They are final: the run ended at 05:23:19 UTC, and the regrade only reads them.
At about 14:20 UTC this agent read three things:

* the `grading` blocks of `results3/newton-conefix-v2/conefix_results.json` (arm 3) and
  `results3/newton-straddle-v1/straddle_results.json` (arm 4);
* arm 4's `straddle` section;
* the two `StructureError` messages in those files.

Nothing from arms 1 and 2 was read. From the Amendment-4 regrade (`results4/`), only the
progress lines quoted to MV2's desktop agent at 09:40 UTC have been seen. They are timing
lines without values:

* both suites started;
* `newton_hull_check#1` ended in 0.4 s;
* `verify_poly_check#2` ended in 1490.6 s;
* `newton_hull_check#3` hit an error after 94.4 s: StructureError;
* `verify_poly_check#4` started.

The `ok_no_skips` lines of the suites were deliberately filtered out, so S0' and C0' are still
unseen.

## Values in the jobs' own grading blocks (run 3)

| item | value |
|---|---|
| arm 3 C0 (job, old test) | fail (1 of 16, the apex-representation test fixed by AMENDMENT-2) |
| arm 3 C1 rigorous improvement | pass; best n = 1, dJ per cone = -2.475649286e-05 |
| arm 3 C2 size | pass; four_dJ_upper = -9.902597144495e-05 |
| arm 3 C3 in job | "pass", but `newton_hull_n4` raised "StructureError: 2 interior facets cross the rim"; the job's own rule counted only the checks that ran |
| arm 3 J_new (float) | 2.1401260211485 |
| arm 4 S0 (job, old test) | fail (the test fixed by AMENDMENT-2) |
| arm 4 S1 expansion | pass |
| arm 4 S2 straddle rigorous gain | pass; two_dJ = -6.058795022716e-06, two_dJ_upper = -6.058766605069e-06, d = 0.0398039, y = 0.9581697 |
| arm 4 S3 in job | pass; newton_hull and verify_poly both agree with the closed form to 3.1e-16 |
| arm 4 S4 combined | fail; best n = 12, total_upper = -9.88157717e-05, newton_hull_ok = false ("StructureError: 10 interior facets cross the rim"), verify_poly_ok = true |

## Prediction 4 of PREREG-THRESHOLD.md: graded

GRADE-THRESHOLD-2.md (commit 507447d, 09:36 UTC) recorded, before any arm-4 output was read,
that arm 4's straddle should reproduce arm 5's value at a = a_LZ: dJ_s = -3.029398e-06 per
junction, d = 0.039804, delta = 0.04183026, to about 1e-10.

Arm 4 stored dJ_mp50 = -3.0293975113578836306765090614e-06 per junction, with
d = 0.03980389719824234 and delta = 0.04183025957119932. Arm 5's full results file has the
same d, delta and 50-digit value, to every digit printed. **Prediction 4 holds.**

The two jobs run the same straddle code, with the same scan grid and optimiser, on what turns
out to be the same junction. So the exact match shows that arm 5's model junction at a_LZ is
the LZ junction as the code builds it. It is a consistency check, not an independent
confirmation of the value. The independent checks of the value are arm 4's newton_hull and
verify_poly cross-checks (S3), and S3' in the regrade.

## What the frozen rules imply (to be confirmed by grade_run3.py)

* **Arm 3 cannot be claimed as a record.** The regrade's C3' requires every pre-registered
  cross-check to have run (n = 1, 4, 16, 64 and the best). `newton_hull_n4` raised a
  StructureError in run 3. Its regrade counterpart, `newton_hull_check#3` (the n = 4 chain,
  by call order), raised one too. So C3' will be "fail", and C3 (job) and C3' will disagree.
  Either alone stops the arm-3 record under AMENDMENT-4.md. This is so even though the
  graded n = 1 body passed both of its own cross-checks.
* **Arm 4 combined cannot be claimed.** S4 failed in the job because newton_hull could not
  build the n = 12 combined body.
* **Arm 4 straddle alone is still open.** It becomes a record only if S0' and S3' pass in the
  regrade, S2's stored values reproduce, and a fresh literature check finds no better body.
  If it holds, the body is the LZ body with one added point on the symmetry axis at each of
  its two cone / flat-face junctions. Its value is J_inf <= 2.140225047120 - 6.0588e-06 =
  2.1402189884 (interval upper bound on the change).

## What the failures probably are (a hypothesis, not tested)

Both errors are the same check inside `newton_hull.build_structure`, a triangle facet whose
plane dips below z = 0 somewhere on the rim. Both bodies have chain points close to the rim,
and newton_hull samples the rim circle at no more than 65,536 points. A facet nearly tangent
to the true circle can then pass between samples. On this reading it is a limitation of the
checker, not of the bodies. verify_poly, which treats the rim differently, accepted both
bodies. Testing this needs a new, separately pre-registered check (an exact-rim version of
the hull check on the n = 4 and n = 12 bodies). The larger arm-3 gain (J_inf <= 2.1401260211)
can be claimed only through such a new test, labelled as written after this gate failed.
