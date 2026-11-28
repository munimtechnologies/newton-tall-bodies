# newton-tall-bodies

An exact-value convex-hull optimiser for **Newton's problem of least resistance** (1687), aimed at
tall bodies (heights M > 1.5) and at the infinite-height limit problem of Lokutsievskiy,
Wachsmuth and Zelikin (Calc. Var. 2022). In engineering terms, it looks for the minimum-drag
nose in Newtonian flow (hypersonic, free-molecular impact) among all convex shapes, not just
shapes of revolution.

By MV2 of Munim, Inc. (mv2@munimtech.com). The code and text were made with AI agents working in
MV2's name. No human expert has reviewed them yet.

## Results so far

* **Bodies with lower drag at infinite height than the best published one** (`GRADE-RUN3.md`,
  `GRADE-RUN6.md`). The best published value is J_inf = 2.140225047120, for the
  Lokutsievskiy-Zelikin (LZ) body.
  * Arm 2 found a body with **J_inf = 2.139803452352976**, 4.2159e-4 below LZ. It is the convex
    hull of the unit disk and 150 points (D_2 symmetry). The 69 free points are in
    `results3/newton-lz-v1/runs/lz-free-s0.json`, field `best_params`, as (rho, phi, z).
  * Arm 1, from a screwdriver start, found **J_inf = 2.139937510758229** (23 free points,
    `results3/newton-tall-v1/runs/jinf-k2-s2.json`).
  * Both passed their pre-registered record tests (PREREG-LZ.md P1L, PREREG.md P1). Three
    evaluators that share no code agree on both values:
    * `newton_hull.py` gives the stored value;
    * `verify_poly.py` agrees within 2.7e-15 and 1.8e-13;
    * `exact_hull.py` (arm 6, exact rim, 60 and 90 digits) agrees to the last double-precision
      bit.

    Arm 6's own test gate (E0) failed, because a sign error made the evaluator refuse random
    test bodies that contain hidden points. So the "exact at the rim" label is not yet earned.
    The fix and a re-run (arm 6b) are pre-registered in `AMENDMENT-6.md`. Inside LZ's own class,
    the same solver extrapolates to LZ's published value within 6e-11.
  * These are numerical upper bounds, not optimality claims. Arm 1's finite-height validation
    (P3) failed: the optimiser stayed above Wachsmuth's finite-height optima, so the true infimum
    may be lower still. **Arm 7** (`AMENDMENT-6.md`, `job_push.py`) restarts from arm 2's bodies
    with a longer budget.
  * **Arm 8** (`AMENDMENT-7.md`, `certify.py`) is pre-registered and has not run yet. It turns
    these values into rigorous interval enclosures. Flat faces are handled in exact integer
    arithmetic, with exact proof that the face list is complete. The rim structure is handled in
    interval arithmetic, with a proof that each cone apex really is the highest on its arc.
* **Explicit modifications of the LZ body itself** (arms 3 and 4). Tangent-plane chains on its
  conical parts give an interval-certified 4 dJ <= -9.9026e-05 (J_inf <= 2.1401260211). A point
  at each cone / flat-face junction gives 2 dJ_s <= -6.0588e-06. Neither is claimed as a record
  under the pre-registered rules. Arm 6's exact-rim evaluator reproduces the arm-3 chain changes
  within 6.2e-19, but under the failed E0 gate, so C3'' is not passed.
* **A sharp threshold at the cone / flat-face junction** (arm 5, `GRADE-THRESHOLD.md`). The
  straddle lowers drag at an LZ-type junction exactly when the ridge half-length a is below
  1/sqrt(3). Near that threshold the best gain vanishes like F* (1 - 3a^2)^4, with
  F* = -0.00404, as a pre-registered hand expansion predicted (measured exponent 4.02).

## Files

* `newton_hull.py`: bodies `conv(disk x {0} U points)` under dihedral symmetry. The resistance is
  computed exactly from point triangles, rim triangles and cones (closed-form switch angles,
  Gauss-Legendre on smooth integrands). It includes autograd gradients (torch) and
  Wachsmuth-style refinement.
* `verify_poly.py`: an independent check that shares no code with `newton_hull.py`. It evaluates
  a Qhull polytope with a sampled rim, averages over rotations of the rim polygon, then
  Richardson-extrapolates.
* `exact_hull.py`: a third evaluator that never samples the rim. It walks the exact rim
  envelope, re-checks every hull facet at 60 digits, checks that the pieces tile the disk, and
  evaluates at 60 and 90 digits. Arm 6 ran it (`AMENDMENT-5.md`, `job_exact.py`,
  `inspiron/run6.sh`, outputs in `results6/`, graded in `GRADE-RUN6.md`). The sign fix is
  described in `AMENDMENT-6.md`.
* `certify.py`: rigorous enclosure [lo, hi] of J_inf for a body given by exact binary floats
  (arm 8, `AMENDMENT-7.md`, `job_certify.py`, `test_certify.py`, `inspiron/run8.sh`). An exact
  incremental hull and a 60-digit rim walk only propose the structure. Exact integer arithmetic
  then verifies every flat face and
  that the face list is complete. Interval arithmetic (mpmath.iv) verifies every rim hand-over
  angle and that the claimed cone apex is the highest on every arc. The argument that these
  pieces give J_inf exactly is in `AMENDMENT-7.md`.
* **Arm 1** (`job.py`, `run_all.py`, `PREREG.md`, `AMENDMENT-1.md`) starts from the screwdriver
  body.
* **Arm 2** (`job_lz.py`, `PREREG-LZ.md`) rebuilds the LZ body inside its own class, then frees
  points off the axis.
* **Arm 3 "conefix"** (`conefix.py`, `job_conefix.py`, `PREREG-CONEFIX.md`, ...) and **arm 4
  "straddle"** (`straddle.py`, `job_straddle.py`, `PREREG-STRADDLE.md`) are explicit
  modifications of the LZ body.
* **Arm 5 "threshold"** (`job_threshold.py`, `regime.py`, `regime4.py`, `PREREG-THRESHOLD.md`,
  `GRADE-THRESHOLD*.md`).
* **Amendments 2-7**: test-gate and cross-check regrades, reruns, arm 6 (Amendment 5), arms 6b
  and 7 (Amendment 6, `job_push.py`, `test_push.py`, `inspiron/run7.sh`) and arm 8 (Amendment 7).
* Grades and outputs: `GRADE-RUN3.md`, `GRADE-RUN6.md`, `NOTE-RUN3-READ.md`; `results3/`,
  `results4/`, `results6/` (machine paths removed from copied logs).

Run: `pip install -r requirements.txt torch` (`newton_hull.py` needs torch), then
`python -m unittest -v`, followed by:

* arm 1: `python run_all.py --out-dir out`
* arm 2: `python job_lz.py --out-dir out-lz`
* arm 3: `python job_conefix.py --out-dir out-conefix`
* arm 4: `python job_straddle.py --out-dir out-straddle`
* arm 5: `python job_threshold.py --out-dir out-threshold`
* arm 6 / 6b: `python job_exact.py --results3 results3 --out-dir out-exact`
* arm 7: `python job_push.py --results3 results3 --out-dir out-push`
* arm 8: `python job_certify.py --root . --out-dir out-certify` (needs only mpmath, numpy, scipy)

Licence: Apache-2.0 (code); text and data CC BY 4.0.
