# newton-tall-bodies

Exact-value convex-hull optimiser for **Newton's problem of least resistance** (1687),
aimed at tall bodies (heights M > 1.5) and the infinite-height limit problem of
Lokutsievskiy, Wachsmuth and Zelikin (Calc. Var. 2022). In engineering terms, this is the
minimum-drag nose in Newtonian (hypersonic, free-molecular impact) flow among all convex
shapes, not just shapes of revolution.

By MV2 of Munim, Inc. (mv2@munimtech.com). The code and text were made with AI agents
working in MV2's name; no human expert has reviewed them yet.

## Results so far

* **A sharp threshold at the cone / flat-face junction** (arm 5, `GRADE-THRESHOLD.md`). The
  straddle modification of arm 4 lowers drag at an LZ-type junction exactly when the ridge
  half-length a is below 1/sqrt(3). Every tested a in [0.500, 0.5754] has an
  interval-certified gain, and no tested a in [0.5774, 0.650] has any gain. The
  Lokutsievskiy-Zelikin body has a = 0.530.
* **A fourth-power law** (`ADDENDUM-THRESHOLD-2.md`, `GRADE-THRESHOLD-2.md`). A hand expansion
  was pre-registered before the numbers were read. It says the best straddle gain vanishes
  like F* (1 - 3a^2)^4, with F* = -0.00404.
  * The measured exponent is 4.02.
  * The ratio to the law is 1.009 and 1.010 at the two points nearest the threshold.
  * The optimal size and depth match the law to 0.3%.
  * All gates passed, including the test_regime4 unit tests.
  * The full arm-5 outputs are in `results-threshold/` (job) and `results-grade2/` (grader).
    `threshold_results.json` should have sha256
    cd01c66de3ae5abb510c8f5aec0744b31aad6fd4e2ea0e2454ab23dee0c63f9a, the value recorded on
    the compute machine before the file was copied. If it does not, the grading is withdrawn.
* **The record attempt** (arms 3 and 4, at the LZ body itself) has run. Its outputs are in
  `results3/`. They have not been graded yet: the pre-registered cross-check regrade
  (Amendment 4) is still running. `NOTE-RUN3-READ.md` records what has been read from them
  and when, and what the frozen rules imply.
  * Prediction 4 (arm 4's straddle at the LZ body = arm 5's value at a_LZ) holds to every
    printed digit, -3.0293975e-06 per junction. Both jobs run the same straddle code, so this
    is a consistency check.
  * Arm 3 cannot be claimed as a record under the pre-registered rules. A required newton_hull
    cross-check on one of its non-best chains (n = 4) could not be computed.
  * The straddle-alone route of arm 4 is still open.

## Files

* `newton_hull.py`: bodies `conv(disk x {0} U points)` under dihedral symmetry. The
  resistance is computed exactly from point triangles, rim triangles and cones
  (closed-form switch angles, Gauss-Legendre on smooth integrands). Autograd gradients
  (torch) and Wachsmuth-style refinement are included.
* `verify_poly.py`: an independent check that shares no code with `newton_hull.py`. It
  evaluates a Qhull polytope with a sampled rim, averaged over rotations of the rim
  polygon, then Richardson-extrapolated.
* **Arm 1** (`job.py`, `run_all.py`, `PREREG.md`, `AMENDMENT-1.md`; job newton-tall-v1)
  starts from the screwdriver body. It covers J_inf, M = 2, 3, 5, and validation against
  Wachsmuth (2025) at M = 1.0 and 1.5.
* **Arm 2** (`job_lz.py`, `PREREG-LZ.md`; job newton-lz-v1) works in two stages:
  * it first rebuilds the Lokutsievskiy-Zelikin body (J_inf = 2.140225047120) inside its
    own class E_1, as a polygonal profile in the symmetry plane, which validates the
    solver against a 12-digit published value;
  * it then frees points off the axis, near the conical part that LWZ proved improvable.
* **Arm 3 "conefix"** (`conefix.py`, `job_conefix.py`, `PREREG-CONEFIX.md`,
  `AMENDMENT-CONEFIX-1.md`, `PREDICTION-CONEFIX-2.md`; job newton-conefix-v2) leaves the
  LZ body intact and replaces only its four conical parts with *tangent-plane chains*:
  points placed where neighbouring tangent planes of the cone meet.
  * The new faces lie on the body's own supporting planes, so the change in drag is
    **exact and in closed form**, with no discretisation. PREREG-CONEFIX.md gives the
    proof that the construction is valid.
  * The change is evaluated at 50 digits and enclosed rigorously in interval arithmetic
    (mpmath), using the fact that it is an exact cubic in the apex position. It is
    cross-checked with both evaluators above.
  * Amendment 1, written before any output, replaced v1's float objective, which loses
    precision for points near the rim, with a cancellation-free one.
* **Arm 4 "straddle"** (`straddle.py`, `job_straddle.py`, `PREREG-STRADDLE.md`,
  `NOTE-STRADDLE-EXPANSION-CHECK.md`; job newton-straddle-v1) works where a conical part
  meets the LZ body's flat face, at rim angle pi/2. Arm 3's chains have to stop there.
  * It adds one point on the symmetry axis where the two cones' tangent planes meet, so
    the drag change is again exact and in closed form.
  * A hand expansion, pre-registered and tested by the job, says this gains at
    **second order** in the size of the modification. LWZ's construction inside a cone
    gains at third order.
  * It can be combined with arm-3 chains.
* **Arm 5 "threshold"** (`job_threshold.py`, `regime.py`, `regime4.py`, `PREREG-THRESHOLD.md`,
  `ADDENDUM-THRESHOLD-1.md`, `ADDENDUM-THRESHOLD-2.md`, `grade_threshold2.py`, and the
  `GRADE-THRESHOLD*.md` files) runs the straddle on the same junction for a whole range of
  ridge half-lengths a. It tests where the gain switches off, and how fast it vanishes there.
* **Amendment 2** (`AMENDMENT-2.md`, `crosscheck_amend2.py`) was written before any graded
  output was read. It fixes one unit test per arm in arms 3 and 4, which compared values
  at two different floating-point representations of the apex. It also regrades the test
  gates and the newton_hull cross-checks of arms 3 and 4 with torch installed, because the
  first runs' environment lacked torch. It changes no graded code.
* **Amendment 3** (`AMENDMENT-3.md`, `inspiron/run3.sh`): the first runs were killed when
  the session that started them ended. All four jobs are rerun once at their pinned
  commits, with torch, under a launcher that does not depend on a session. The rerun
  outputs (`results3/`) are what is graded. The killed run's partial output is kept only as a record.
* **Amendment 4** (`AMENDMENT-4.md`, `crosscheck_staged.py`, `grade_run3.py`,
  `inspiron/run4.sh`): the amendment-2 regrade of the rerun reached its 90-minute limit.
  It is rerun once, unchanged, with a 900-minute limit, and saves after every stage.
  `grade_run3.py` then grades the record attempt mechanically. It started on Inspiron at
  08:29 UTC on 2026-11-28 as the user unit newton-run4.
* Tests: `test_newton_hull.py`, `test_lz.py`, `test_conefix.py`, `test_straddle.py`,
  `test_threshold.py`, `test_regime.py`, `test_regime4.py`.
* `results-threshold/`, `results-grade2/`: arm-5 outputs and their grading.
* `results3/`: the run-3 outputs of arms 1-4 (and the two timed-out regrade attempts, kept
  only as a record). Ungraded until the Amendment-4 regrade finishes.

Run: `pip install -r requirements.txt torch` (torch is needed by `newton_hull.py`), then
`python -m unittest -v`, followed by:

* arm 1: `python run_all.py --out-dir out`
* arm 2: `python job_lz.py --out-dir out-lz`
* arm 3: `python job_conefix.py --out-dir out-conefix`
* arm 4: `python job_straddle.py --out-dir out-straddle`
* arm 5: `python job_threshold.py --out-dir out-threshold`, then
  `python grade_threshold2.py --results out-threshold/threshold_results.json --out out-threshold/grade2.json`
* amendment 2: `python crosscheck_amend2.py --conefix-json out-conefix/conefix_results.json --straddle-json out-straddle/straddle_results.json --out-dir out-amend2`
  (or the staged driver `crosscheck_staged.py`, which takes the same arguments)

For a quick smoke run, add `--minutes-scale 0.05` to arms 1 and 2,
`--seconds-per-start 5 --n-max 8` to arm 3, or `--seconds-per-start 5 --n-max 4` to arm 4.

Licence: Apache-2.0 (code); text and data CC BY 4.0.
