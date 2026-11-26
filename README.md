# newton-tall-bodies

Exact-value convex-hull optimiser for **Newton's problem of least resistance** (1687),
aimed at tall bodies (heights M > 1.5) and the infinite-height limit problem of
Lokutsievskiy, Wachsmuth and Zelikin (Calc. Var. 2022). In engineering terms, this is the
minimum-drag nose in Newtonian (hypersonic, free-molecular impact) flow among all convex
shapes, not just shapes of revolution.

By MV2 of Munim, Inc. (mv2@munimtech.com). The code and text were made with AI agents
working in MV2's name; no human expert has reviewed them yet.

* `newton_hull.py`: bodies `conv(disk x {0} U points)` under dihedral symmetry. The
  resistance is computed exactly from point triangles, rim triangles and cones (closed-form
  switch angles, Gauss-Legendre on smooth integrands). Autograd gradients and
  Wachsmuth-style refinement are included, along with an independent polyhedral check.
* `test_newton_hull.py`: closed-form checks (cones, the screwdriver body of LWZ 2022),
  area tiling, gradients against finite differences, and agreement with the independent
  evaluator.
* `job.py` / `run_all.py`: the pre-registered runs and automatic grading. See `PREREG.md`.
* `results/`: outputs, added once the runs finish.

Run: `pip install -r requirements.txt torch`, then `python -m unittest -v` and
`python run_all.py --out-dir out`.

Licence: Apache-2.0 (code); text and data CC BY 4.0.
