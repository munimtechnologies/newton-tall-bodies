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
  and Wachsmuth-style refinement are included.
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
  `AMENDMENT-CONEFIX-1.md`; job newton-conefix-v2) leaves the LZ body intact and replaces
  only its four conical parts with *tangent-plane chains*: points placed where
  neighbouring tangent planes of the cone meet.
  * The new faces lie on the body's own supporting planes, so the change in drag is
    **exact and in closed form**, with no discretisation. PREREG-CONEFIX.md gives the
    proof that the construction is valid.
  * The change is evaluated at 50 digits and enclosed rigorously in interval arithmetic
    (mpmath), using the fact that it is an exact cubic in the apex position. It is
    cross-checked with both evaluators above.
  * Amendment 1, written before any output, replaced v1's float objective, which loses
    precision for points near the rim, with a cancellation-free one.
* Tests: `test_newton_hull.py`, `test_lz.py`, `test_conefix.py`.
* `results/`: outputs, added once the runs finish.

Run: `pip install -r requirements.txt torch`, then `python -m unittest -v`,
`python run_all.py --out-dir out` (arm 1), `python job_lz.py --out-dir out-lz` (arm 2) and
`python job_conefix.py --out-dir out-conefix` (arm 3). Add `--minutes-scale 0.05` to arms
1 and 2, or `--seconds-per-start 5 --n-max 8` to arm 3, for a quick smoke run.

Licence: Apache-2.0 (code); text and data CC BY 4.0.
