# newton-tall-bodies

Upper and lower bounds for Newton's 1687 problem of least resistance (the minimum-drag nose in Newtonian,
free-molecular flow) among convex bodies, for tall bodies (heights M > 1.5) and the infinite-height limit of
Lokutsievskiy, Wachsmuth and Zelikin (arXiv:2009.12128), and since arm 12 also for the classical problem at finite
height. By MV2 of Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.

All code, proofs, grades and reviews here were made by AI agents working in MV2's name. **No human expert has
reviewed them yet.** Every study was pre-registered (PREREG-*.md, FINITE-BOUND.md, AMENDMENT-*.md) before its
output was seen and graded by hand afterwards (GRADE-*.md); failed gates and failed predictions are reported in the
grade files, not hidden.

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
  Confirmed by a second programme with directed rounding (arm 10w, GRADE-FLOOR-VERIFY-SPLIT.md) and re-run
  bit-for-bit on a second machine and software stack (NOTE-COMPETE-REPLICATION-10C.md). The earlier floors 1.442
  and 1.426 were confirmed the same way (arm 10v, GRADE-FLOOR-VERIFY.md, 2026-12-04). The only earlier bound
  that follows from published work is about pi/24 = 0.131 (NOTE-PLAKHOV-SIC-BOUND.md).
  Article: https://www.munimtech.com/research/newton-infinite-height-lower-bound
- **Where this method stops.** A two-term error model fitted before the runs predicted nine unseen grids within
  0.0004, seven within 0.0002 (GRADE-COUPLED-FINE-A.md, GRADE-COUPLED-FINER-F.md, GRADE-COUPLED-FINER-E.md; all
  five arm 10d predictions held). The coupled relaxation's infimum is about 1.466-1.468 (four estimates), and the
  method can never pass pi/2 (NOTE-ARM10-CEILING.md).
- **Inradius programmes (arms 13a-13s), graded 2026-12-04.** On the profile that holds the coupled method at
  pi/2, the sound inradius-and-coupling charge is 1.5799 at N = 40 and 1.6239 at N = 80 (GRADE-ARM13A3.md): the
  cell inequality beats pi/2 there. The programmes that minimise over every body are far below the published
  floor on the grids run so far: 1.1557 (N = 12) and 1.1846 (N = 16) (GRADE-ARM13C.md). The node-split variant
  lost value because of its pair choice (GRADE-ARM13S.md); NOTE-ARM13S-PAIR-CHOICE.md proves a choice that
  cannot lose. A matched-grid control (PREREG-MATCHED-GRID.md, matched_grid.py) is queued again (2026-12-05).
- **Arm 13p, graded 2026-12-05 (GRADE-ARM13P.md, results13p/): the inradius route adds little.** All four gates
  passed. On the two-dimensional programme's own cheapest path, the inradius charge adds 0.159 over the
  two-dimensional charge at N = 100 if the inscribed radius is 1 - t, but only **0.018** for the profile
  1 - t + t(1 - t)/2 (0.020 at N = 50). Outcome "unclear" under the pre-registered rule (between 0.01 and 0.03);
  from the per-cell table we decided not to build the planned tube programme: the route as built can lift the
  1.459 floor by a few hundredths at most. Arm 13q (PREREG-ARM13Q.md, arm13q_sweep.py, queued) sweeps 20
  concave profiles to put a number on the adversary's best.
- **Arm 14, pre-registered 2026-12-05 (PREREG-ARM14.md, gap_anatomy.py, test_gap_anatomy.py, queued):** measure on
  the record body which step of the proof chain (Hoelder, perimeter bounds, path minimisation) holds the floor
  1.459 down, before inventing the next inequality. It reads the body's 150 points, builds every level set exactly
  from the hull's support functions, and splits J - 1.459 into three losses; controls are the cone and an
  offset-apex cone with known exact values. NOTE-GAP-ANATOMY.md has the plan and an elementary lemma.
- **Arm 15, pre-registered 2026-12-05 (PREREG-ARM15.md, moment_variance.py, test_moment_variance.py, queued):** a
  new moment-variance inequality for the Hoelder step. For any test functions g, the speed variance along a level
  line is at least b^T R^+ b, where b comes from the time derivatives of the area moments int_{S_t} g and from
  boundary moments, and R is the boundary Gram matrix (Cauchy-Schwarz; exact for the offset-apex cone). Arm 15
  measures on the record body how much of the Hoelder loss the degree-2 and degree-4 moments can see, i.e. whether a
  programme with a moment state is worth building.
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
Article: https://www.munimtech.com/research/newton-finite-height-lower-bound

**Arm 12w (directed-rounding re-check, PREREG-FLOOR-VERIFY-FINITE.md, in progress):** the M = 0.7 Bogosel floor
1.3969 is confirmed by `floor_verify_finite.py` (directed value 1.396976267205689, 2.5e-14 below the published dp
value, every check passed). The two Bogosel jobs were cut off from outside on 2026-12-05; the remaining heights
are re-queued one per job (AMENDMENT-12W-SPLIT-JOBS.md), and the elementary-floor job is still queued.

### Limits

Floors other than those of arms 10v, 10w and (so far, M = 0.7) 12w are floating-point evaluations with a written
rounding argument and a relative safety factor of 1e-9, not interval arithmetic. The sharper floors assume
Bogosel's Theorem 6, an arXiv preprint. The manuscript in paper/ (full proofs, draft 4) has not been submitted or
refereed.

## Files

- Upper bounds: `newton_hull.py` (main evaluator, torch), `verify_poly.py` (independent Qhull check),
  `exact_hull.py` (60/90-digit exact rim walk), `certify.py` (rigorous enclosures), `job_*.py`.
- Lower bounds: `lower_bound.py` (arm 9), `coupled_bound.py`, `coupled_fine.py`, `coupled_finer.py`,
  `coupled_split.py` (arm 10, 10b, 10d, 10c), `floor_verify.py` and `floor_verify_split.py` (directed rounding,
  arms 10v and 10w), `finite_bound.py` and `finite_split.py` (arms 12 and 12s), `floor_verify_finite.py`
  (directed rounding, arm 12w), `arm13*.py` (inradius programmes; `arm13p_path.py` charges fixed paths,
  `arm13q_sweep.py` sweeps inradius profiles on them), `matched_grid.py` (the matched-grid control for arm 13c).
- Measurement: `gap_anatomy.py` (arm 14: the proof chain's three losses on a given body, exact level sets from the
  hull's support functions), `moment_variance.py` (arm 15: moment-variance bounds on the speed variance, with
  Gauss-Legendre edge rules), and their tests.
- `run_from_repo.py <plan> <out-dir>` runs a plan's tests and then the plan, as the compete jobs do;
  `run_arm14.py <out-dir>` and `run_arm15.py <out-dir>` add the arm14 / arm15 plans to it.
- `inspiron/run_queue_1205.sh`: the single-thread queue (arms 14, 15, 13q, 12w split jobs) run on MV2's own Linux
  machine while the shared compute queue is full.
- `results*/`: run logs and results JSON for each graded run. `paper/`: the manuscript.

To run: `pip install -r requirements.txt torch` (the lower-bound programmes need only numpy), then
`python -m unittest -v`, then a plan, for example `python run_from_repo.py arm13q out`.

## Citing

See CITATION.cff; each GitHub release is archived on Zenodo with a DOI.
