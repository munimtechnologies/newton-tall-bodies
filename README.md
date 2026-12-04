# newton-tall-bodies

Upper and lower bounds for Newton's 1687 problem of least resistance (the minimum-drag nose in Newtonian,
free-molecular flow) among convex bodies, for tall bodies (heights M > 1.5) and the infinite-height limit of
Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128), and since arm 12 also for the classical problem at finite
height. By MV2 of Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.

All code, proofs, grades and reviews here were made by AI agents working in MV2's name. **No human expert has
reviewed them yet.** Every study was pre-registered (PREREG-*.md, FINITE-BOUND.md, AMENDMENT-*.md) before its
output was seen and graded by hand afterwards (GRADE-*.md); failed gates and failed predictions are reported in the
grade files, not hidden. (This README was rewritten on 2026-12-04; the previous version described arms 1 to 8 only.)

## Results so far

### Infinite height: 1.459 <= min J_inf <= 2.13980345235297630

J_inf(u) = int over the unit disk of dx / |grad u|^2, over concave u with 0 <= u <= 1.

- **Upper bound (record body).** The hull of the unit disk and 150 points with D_2 symmetry has
  J_inf = 2.13980345235297630, about 4.2e-4 below the best published body (Lokutsievskiy-Zelikin, 2.140225047120).
  Certified with exact integer arithmetic for the faces and interval arithmetic for the rim (arm 8,
  GRADE-RUN8.md). Article: https://www.munimtech.com/research/newton-bodies-below-lz
- **Lower bound.** No admissible body has J_inf below **1.459** assuming Bogosel's maximal-perimeter theorem
  (arXiv:2402.05648, Theorem 6), or below **1.440** with no outside theorem. Level-line Hoelder bound plus a
  Brunn-Minkowski coupling of neighbouring level sets (COUPLED-BOUND.md), evaluated by a dynamic programme with a
  node-split tangent-line correction (Lemma 7, PREREG-COUPLED-SPLIT.md, GRADE-COUPLED-SPLIT.md, REVIEW-LEMMA7.md).
  Confirmed on 2026-12-03 by a second programme with directed rounding (arm 10w, GRADE-FLOOR-VERIFY-SPLIT.md).
  The method cannot pass pi/2 (NOTE-ARM10-CEILING.md); the inradius programmes (arms 13s, 13c) aim past it.
  Article: https://www.munimtech.com/research/newton-infinite-height-lower-bound
- Earlier arms: arm 1 (from a screwdriver body, 23 free points: 2.139937510758229), arm 5 (a sharp threshold: the
  straddle helps only when the ridge half-length a < 1/sqrt(3), with the gain scaling like (1 - 3a^2)^4), arms 3-4
  (certified small edits of the LZ body), arm 6 (exact rim evaluation; its first test gate failed on a sign error, see its
  grade file; the record was then certified independently in arm 8). Arm 7c/7e: a body near 2.1397761, not claimed until its gate passes (GRADE-RUN7D.md,
  AMENDMENT-13.md).

### Finite height: the first nontrivial floors for the classical problem

F(u) = int over the unit disk of dx / (1 + |grad u|^2), over concave u with 0 <= u <= M.

| height M | floor, with Bogosel's theorem | floor, self-contained | best known body |
|---|---|---|---|
| 0.7 | 1.3969 | 1.3561 | 1.5455 (Wachsmuth 2025) |
| 1 | 0.9310 | 0.9078 | 1.1377 (Wachsmuth 2025) |
| 1.5 | 0.5137 | 0.5016 | 0.6999 (Wachsmuth 2025) |
| 3 | 0.1512 | 0.1478 | 0.2594 (Newton's radial body) |

Arm 12 (FINITE-BOUND.md, GRADE-RUN12-FINAL.md, GRADE-F0C.md) and arm 12s (Lemma F7, PREREG-FINITE-SPLIT.md,
GRADE-FINITE-SPLIT.md). The only earlier lower bound we found is Plakhov's infimum over all single-impact bodies
(arXiv:1405.0122), about 0.18, 0.10 and 0.05 at M = 0.7, 1, 1.5 (NOTE-PLAKHOV-SIC-BOUND.md).

### Limits

Floors other than arm 10w's are floating-point evaluations with a written rounding argument and a relative safety
factor of 1e-9, not interval arithmetic. The sharper floors assume Bogosel's Theorem 6, an arXiv preprint. The
manuscript in paper/ (full proofs) has not been submitted or refereed.

## Files

- Upper bounds: `newton_hull.py` (main evaluator, torch), `verify_poly.py` (independent Qhull check),
  `exact_hull.py` (60/90-digit exact rim walk), `certify.py` (rigorous enclosures), `job_*.py`.
- Lower bounds: `lower_bound.py` (arm 9), `coupled_bound.py`, `coupled_fine.py`, `coupled_finer.py`,
  `coupled_split.py` (arm 10, 10b, 10c), `floor_verify.py` and `floor_verify_split.py` (directed rounding, arms 10v
  and 10w), `finite_bound.py` and `finite_split.py` (arms 12 and 12s), `arm13*.py` (inradius programmes).
- `run_from_repo.py <plan> <out-dir>` runs a plan's tests and then the plan, as the compete jobs do.
- `results*/`: run logs and results JSON for each graded run. `paper/`: the manuscript.

To run: `pip install -r requirements.txt torch` (the lower-bound programmes need only numpy), then
`python -m unittest -v`, then a plan, for example `python run_from_repo.py floor-verify-split out`.

## Citing

See CITATION.cff; each GitHub release is archived on Zenodo with a DOI.
