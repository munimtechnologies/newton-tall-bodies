# newton-tall-bodies

Exact-value convex-hull optimiser for **Newton's problem of least resistance** (1687),
aimed at tall bodies (heights M > 1.5) and the infinite-height limit problem of
Lokutsievskiy, Wachsmuth and Zelikin (Calc. Var. 2022). In engineering terms, this is the
minimum-drag nose in Newtonian (hypersonic, free-molecular impact) flow among all convex
shapes, not just shapes of revolution.

By MV2 of Munim, Inc. (mv2@munimtech.com). The code and text were made with AI agents
working in MV2's name; no human expert has reviewed them yet.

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
* **Amendment 2** (`AMENDMENT-2.md`, `crosscheck_amend2.py`) was written before any graded
  output was read. It fixes one unit test per arm in arms 3 and 4, which compared values
  at two different floating-point representations of the apex. It also regrades the test
  gates and the newton_hull cross-checks of arms 3 and 4 with torch installed, because the
  first runs' environment lacked torch. It changes no graded code.
* **Amendment 3** (`AMENDMENT-3.md`, `inspiron/run3.sh`): the first runs were killed when
  the session that started them ended. All four jobs are rerun once at their pinned
  commits, with torch, under a launcher that does not depend on a session. The rerun
  outputs are what is graded. The killed run's partial output is kept only as a record.
* Tests: `test_newton_hull.py`, `test_lz.py`, `test_conefix.py`, `test_straddle.py`.
* `results/`: outputs, added once the runs finish.

Run: `pip install -r requirements.txt torch` (torch is needed by `newton_hull.py`), then
`python -m unittest -v`, followed by:

* arm 1: `python run_all.py --out-dir out`
* arm 2: `python job_lz.py --out-dir out-lz`
* arm 3: `python job_conefix.py --out-dir out-conefix`
* arm 4: `python job_straddle.py --out-dir out-straddle`
* amendment 2: `python crosscheck_amend2.py --conefix-json out-conefix/conefix_results.json --straddle-json out-straddle/straddle_results.json --out-dir out-amend2`

For a quick smoke run, add `--minutes-scale 0.05` to arms 1 and 2,
`--seconds-per-start 5 --n-max 8` to arm 3, or `--seconds-per-start 5 --n-max 4` to arm 4.

Licence: Apache-2.0 (code); text and data CC BY 4.0.
