# newton-tall-bodies

Exact-value convex-hull optimiser for **Newton's problem of least resistance** (1687),
aimed at tall bodies (heights M > 1.5) and the infinite-height limit problem of
Lokutsievskiy, Wachsmuth and Zelikin (Calc. Var. 2022). In engineering terms, this is the
minimum-drag nose in Newtonian (hypersonic, free-molecular impact) flow among all convex
shapes, not just shapes of revolution.

By MV2 of Munim, Inc. (mv2@munimtech.com). The code and text were made with AI agents
working in MV2's name; no human expert has reviewed them yet.

## Results so far

* **Bodies with lower drag than the best published one at infinite height** (`GRADE-RUN3.md`).
  The best published value is J_inf = 2.140225047120, for the Lokutsievskiy-Zelikin (LZ) body.
  * Arm 2 found a body with **J_inf = 2.139803452352976**, which is 4.2159e-4 below LZ. It is
    the convex hull of the unit disk and 150 points (D_2 symmetry; 69 free points in
    `results3/newton-lz-v1/runs/lz-free-s0.json`, field `best_params` as (rho, phi, z)).
  * Arm 1, from a screwdriver start, found **J_inf = 2.139937510758229** (23 free points,
    `results3/newton-tall-v1/runs/jinf-k2-s2.json`).
  * Both passed their pre-registered record tests (PREREG-LZ.md P1L, PREREG.md P1). The
    independent polyhedral evaluator `verify_poly.py`, which shares no code with the exact
    evaluator, agrees within 2.7e-15 and 1.8e-13. The same solver, run inside LZ's own class,
    extrapolates to LZ's published value within 6e-11.
  * These are numerical upper bounds (double precision, two agreeing methods), not interval
    certificates and not optimality claims. Arm 1's finite-height validation (P3) failed: the
    optimiser stayed above Wachsmuth's finite-height optima, so the true infimum may be lower
    still. Arm 6 (`AMENDMENT-5.md`) re-evaluates the bodies exactly at the rim, at 60 and 90 digits.
* **Explicit modifications of the LZ body itself** (arms 3, 4). Tangent-plane chains on its
  conical parts give an interval-certified 4 dJ <= -9.9026e-05 (J_inf <= 2.1401260211), and a
  point at each cone / flat-face junction gives 2 dJ_s <= -6.0588e-06. Neither is claimed as a
  record under the pre-registered rules. Arm 3's newton_hull cross-check could not build one
  chain body. Arm 4's unit-test gate (S0') failed on three test defects, described in
  GRADE-RUN3.md.
* **A sharp threshold at the cone / flat-face junction** (arm 5, `GRADE-THRESHOLD.md`). The
  straddle lowers drag at an LZ-type junction exactly when the ridge half-length a is below
  1/sqrt(3). The best gain vanishes like F* (1 - 3a^2)^4 with F* = -0.00404 (pre-registered
  hand expansion; measured exponent 4.02). Outputs are in `results-threshold/` and `results-grade2/`.

## Files

* `newton_hull.py`: bodies `conv(disk x {0} U points)` under dihedral symmetry. The
  resistance is computed exactly from point triangles, rim triangles and cones
  (closed-form switch angles, Gauss-Legendre on smooth integrands). Autograd gradients
  (torch) and Wachsmuth-style refinement are included.
* `verify_poly.py`: an independent check that shares no code with `newton_hull.py`. It
  evaluates a Qhull polytope with a sampled rim, averaged over rotations of the rim
  polygon, then Richardson-extrapolated.
* `exact_hull.py` (arm 6): a third evaluator that never samples the rim. It walks the exact
  rim envelope, re-checks every hull facet at 60 digits, checks that the pieces tile the disk,
  and evaluates at 60 and 90 digits. `job_exact.py` and `inspiron/run6.sh` run it on the
  record bodies and the arm-3 chains (`AMENDMENT-5.md`).
* **Arm 1** (`job.py`, `run_all.py`, `PREREG.md`, `AMENDMENT-1.md`; job newton-tall-v1)
  starts from the screwdriver body. It covers J_inf, M = 2, 3, 5, and validation against
  Wachsmuth (2025) at M = 1.0 and 1.5.
* **Arm 2** (`job_lz.py`, `PREREG-LZ.md`; job newton-lz-v1) first rebuilds the LZ body inside
  its own class E_1 (validation), then frees points off the axis near the conical part that
  LWZ proved improvable.
* **Arm 3 "conefix"** (`conefix.py`, `job_conefix.py`, `PREREG-CONEFIX.md`,
  `AMENDMENT-CONEFIX-1.md`, `PREDICTION-CONEFIX-2.md`) replaces the LZ body's conical parts
  with tangent-plane chains. The drag change is exact, in closed form, and enclosed in interval
  arithmetic.
* **Arm 4 "straddle"** (`straddle.py`, `job_straddle.py`, `PREREG-STRADDLE.md`,
  `NOTE-STRADDLE-EXPANSION-CHECK.md`) adds one point where a conical part meets the flat face.
* **Arm 5 "threshold"** (`job_threshold.py`, `regime.py`, `regime4.py`, `PREREG-THRESHOLD.md`,
  addenda and `GRADE-THRESHOLD*.md`) scans the junction over ridge half-lengths.
* **Amendments 2-4** (`AMENDMENT-2.md` to `AMENDMENT-4.md`, `crosscheck_amend2.py`,
  `crosscheck_staged.py`, `grade_run3.py`, `inspiron/run3.sh`, `inspiron/run4.sh`) cover the
  test-gate and cross-check regrade, the rerun after the first runs were killed, and the
  900-minute regrade. **Amendment 5** (`AMENDMENT-5.md`) is arm 6, written after the grade was read.
* Grade and records: `GRADE-RUN3.md`, `NOTE-RUN3-READ.md`; outputs `results3/` (run 3) and
  `results4/` (regrade, with machine paths removed from the copies).
* Tests: `test_newton_hull.py`, `test_lz.py`, `test_conefix.py`, `test_straddle.py`,
  `test_threshold.py`, `test_regime.py`, `test_regime4.py`, `test_exact_hull.py`.

Run: `pip install -r requirements.txt torch` (torch is needed by `newton_hull.py`), then
`python -m unittest -v`, followed by:

* arm 1: `python run_all.py --out-dir out`
* arm 2: `python job_lz.py --out-dir out-lz`
* arm 3: `python job_conefix.py --out-dir out-conefix`
* arm 4: `python job_straddle.py --out-dir out-straddle`
* arm 5: `python job_threshold.py --out-dir out-threshold`, then
  `python grade_threshold2.py --results out-threshold/threshold_results.json --out out-threshold/grade2.json`
* arm 6: `python job_exact.py --results3 results3 --out-dir out-exact`
* amendment 2: `python crosscheck_amend2.py --conefix-json out-conefix/conefix_results.json --straddle-json out-straddle/straddle_results.json --out-dir out-amend2`

Licence: Apache-2.0 (code); text and data CC BY 4.0.
