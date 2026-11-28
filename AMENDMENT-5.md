# Amendment 5 (arm 6): exact-rim, high-precision re-evaluation of the record bodies

Written 2026-11-28 at about 17:40 UTC, **after** the run-3 grade was read (GRADE-RUN3.md) and
**before** `exact_hull.py` has been run on anything. Made with AI agents working in the name of
MV2 (Munim, Inc.). Licence: Apache-2.0 (code), CC BY 4.0 (text).

## Why

* Arms 1 and 2 passed their pre-registered record tests (P1, P1L). Their bodies were evaluated
  in double precision by `newton_hull.py` and checked by `verify_poly.py`. Both evaluators find
  the rim structure from rim samples, so neither is exact at the rim.
* Arm 3's record gate failed because `newton_hull.py` could not build one chain body
  (n = 4). Our diagnosis (GRADE-RUN3.md) is that its rim sampling misses facets nearly tangent
  to the circle.
* `exact_hull.py` is a third evaluator. It shares no code with the other three. It walks the
  rim envelope exactly (closed-form switch angles), uses Qhull only for the hull of the finite
  point set, re-checks every facet at 60 digits (support, and clearance of the circle), checks
  that the pieces tile the disk, and evaluates everything at 60 and at 90 digits.

This arm is labelled plainly as **written after the arm-3 gate failed and after the arm-1/2
records were read**. It cannot rescue a failed verdict. It adds a stronger check of the claimed
bodies and tests the arm-3 diagnosis. Its outcome is reported whichever way it goes.

## Fixed now (job_exact.py, run once by inspiron/run6.sh)

Inputs, unchanged from run 3: `results3/newton-lz-v1/runs/lz-free-s{0,1}.json`,
`results3/newton-tall-v1/runs/jinf-k2-s2.json`, `jinf-k2-s0.json`, `jinf-k1-s0.json`, and the
chains n = 1, 4, 16, 64 of `results3/newton-conefix-v2/conefix_results.json`. The bodies are the
D_k images of `best_params`, built with the same float operations and duplicate tolerance as
the optimiser.

* **E0 (tests).** `test_exact_hull.py` must pass every test, none skipped. The tests cover a single
  cone (closed form), the screwdriver body (closed form), the cone integral (quadrature), random
  bodies (60 vs 90 digits, two rim-walk start angles, a quarter-turn rotation, agreement with
  verify_poly within 1e-8), and one arm-3 chain against the 50-digit closed form.
* **E1 (record bodies).** For lz-free-s0 (arm 2's best) and, separately, jinf-k2-s2 (arm 1's best),
  all of the following must hold:
  - the exact-rim value agrees with the stored value within 1e-11;
  - the 60- and 90-digit values agree within 1e-45, with the same structure;
  - no point lies more than 1e-12 above any facet used;
  - the body is admissible (all heights <= 1, all radii < 1);
  - the value is at most 2.140225047120 - 1e-6.
  A pass on E0 and E1 is reported as "record value re-evaluated exactly at the rim, to 60/90
  digits". It is still not interval arithmetic, and it is not a claim of optimality.
* **E2 (arm-3 chains, C3'').** For each of n = 1, 4, 16, 64, the exact-rim change of
  conv(disk U {(a, 0, 1)} U chain) agrees with the 50-digit closed form within 1e-12, and every
  check completes. Together with verify_poly's C3' results (already passed), E0 + E2 make the
  replacement gate **C3''**. The arm-3 result (4 dJ <= -9.9026e-05, so J_inf <= 2.1401260211 for
  an explicit modification of the LZ body itself) is then reported as "cross-checked under
  Amendment 5". It is never relabelled as having passed the original rule.
* **E3 (other bodies, exploratory).** lz-free-s1, jinf-k2-s0 and jinf-k1-s0 are evaluated and
  reported, with no pass rule attached.
* If E1 fails for a body, that body's record claim is **withdrawn** on the website and in the
  repo, and the reason is published.

## Arm 4 test defects (fixed for future use only)

The three S0' failures (GRADE-RUN3.md) stand. Nothing here regrades arm 4. For any future use,
an interval upper bound must be written out rounded up (outward), not to nearest. The test
generator must respect Y_MIN, and the apex-range width limit must be derived, not guessed.

## Run

`inspiron/run6.sh` checks that the `w-exact` worktree sits at the commit containing this file,
with no tracked changes. It runs job_exact.py in venv-torch with one thread, as the systemd user
unit newton-run6, writing `results6/`. It writes `results6/DONE6.txt` at the end.
