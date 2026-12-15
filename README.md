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

### Infinite height: 1.459 <= min J_inf <= 2.13976360

**Current certified record (arm 7g, graded in GRADE-ARM7G.md):** J_inf <= 2.13976360. The body push7g-c (state in `results7g/runs/push7g-c.json`, the hull of the unit disk and 218 points counting its D_2 images) has J_inf in the certified interval [2.139763595825732861487521343861112201474537361, 2.139763595825732861487521343861112201474726674], 2.46e-6 below the arm 7f record, 1.25e-5 below arm 7e, 3.99e-5 below arm 8 and 4.61e-4 below the best published body (Lokutsievskiy-Zelikin, 2.140225047120). Values and the interval: `results7g/certified_7g.json`. It was found by restarting the unchanged arm 7c optimiser from the arm 7f body with a new random stream; 70 % of the gain came from the final polish level. The arm 7e, arm 7f and arm 7g certificates were each repeated string-identically on a second machine (`results-recert7e/`, `results-recert7f/`, `results-recert7g/`, GRADE-RECERT7F.md, GRADE-RECERT7G.md; the arm 7g repeat on 2026-12-15). A 2 x 2 restart (refinement plan x polish length, arm 7h, PREREG-ARM7H.md, `job7h/`) is running. The certified gains of successive restarts have shrunk: 2.7e-5, 1.0e-5, 2.5e-6.

The zonoid-schedule family (level sets: a shrinking disk plus segments in M directions) has **converged at M = 32 to 2.140226909** (GRADE-ARM22C.md; SLSQP stopped by itself after about 1,940 iterations in arms 22a and 22c, KKT residual 4.9e-8), only 1.86e-6 above the published LZ body and not below it. At M = 16 a finer height mesh gains only 1.9e-6 (GRADE-ARM22B.md). The first M = 64 job was lost before it saved a body (GRADE-ARM22D.md). Arm 22e (PREREG-ARM22E.md, `job22e/`) reruns M = 64 from the converged M = 32 body with a working-set optimiser and resumable checkpoints. Its first run was interrupted after 80 iterations at 63.5 s each (AMENDMENT-ARM22E-V1.md), and a resumed run is queued. Arm 22f (PREREG-ARM22F.md, `job22f/`) runs the same start with a trust-region SQP that uses the exact Hessian (J is a quartic polynomial of the slopes) and Clarabel QPs, to find out whether M = 64, and then M = 128, can converge in one job. It is queued. Arm 22g (PREREG-ARM22G.md, `job22g/`) runs the same SQP at M = 128 (2,640 slopes) straight from the converged M = 32 body, on whichever machine has room, to place the next point of the curve before the M = 64 jobs run. It is queued. For M = 256, where the dense constraint matrix would need 1.9 GB, a sparse assembly that reproduces `zonoid20.Family.constraints` bit for bit is written and queued for its check (TOOL-SPARSE.md, `jobsp/`).

J_inf(u) = int over the unit disk of dx / |grad u|^2, over concave u with 0 <= u <= 1.

- **Upper bound (record body).** Record history: Lokutsievskiy-Zelikin 2.140225047120 (published); arm 8
  2.13980345235297630 (hull of the disk and 150 points, GRADE-RUN8.md); arm 7e 2.13977610016534114
  (GRADE-ARM7E.md); arm 7f 2.13976605095585651 (GRADE-ARM7F.md); arm 7g 2.13976359582573287 (GRADE-ARM7G.md).
  Each is certified with exact integer arithmetic for the faces and interval arithmetic for the rim.
  Article: https://www.munimtech.com/research/newton-bodies-below-lz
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
  method can never pass pi/2 (NOTE-ARM10-CEILING.md). NOTE-ARM17-RIDGE.md (2026-12-07, by hand, being computed in
  arm 17a) lowers that ceiling to about **1.483** for every floor that charges levels by Hoelder's inequality: the
  hull of the disk and a full diameter at height 1 is a real body whose Hoelder cost is about 1.483, while its true
  cost is 2.5207.
- **Arm 14, graded 2026-12-07 (GRADE-ARM14.md, results14/): where the gap lives.** All gates passed and all seven
  predictions held. On the record body the gap 0.681 between its cost and the floor splits into a Hoelder loss of
  0.363 (53 %), a perimeter-bound loss of 0.009 (1 %) and a path loss of 0.309 (45 %). The perimeter bounds are not
  the problem; the elementary lemma F_t >= H_t + 2 m V_t sees 67 % of the Hoelder loss.
- **Arm 16a, graded 2026-12-07 (GRADE-ARM16A.md, results16a/): dead.** A programme that also carries each level
  set's polar moment about the disk centre (NOTE-ARM16-MOMENT-STATE.md, Lemmas M1 to M5) gains exactly 0 on the
  floor's own optimal paths, with every gate passed.
- **Arm 13q, graded 2026-12-07 (GRADE-ARM13Q.md, results13q/): capped.** Over 20 inradius profiles, the smallest
  gain of the inradius charge on the two-dimensional optimum's path is 0.018 at N = 100 (0.013 on the Bogosel
  path at N = 200), so the route can lift the floor by a hundredth or two at most. It is closed.
- **Arm 17a, pre-registered 2026-12-07 (PREREG-ARM17A.md, ridge_shape.py, test_ridge_shape.py, queued):** computes
  the ridge ceiling, checks the published floors against the ridge family, and measures on the record body and on
  the ridges how much of the Hoelder loss the lemma term and the pointwise charge of NOTE-ARM11-POINTWISE.md see.
- **Arm 17s, desk note and pre-registered check 2026-12-08 (NOTE-ARM17-SPLIT.md, PREREG-ARM17S.md,
  split_identity.py, test_split_identity.py, queued):** an exact splitting of J into a "hull part"
  4 intint h v^3 - (3/2) int v(.,1)^2 (1 - |x(.,1)|^2) plus an acceleration term that is never negative and is zero
  on every hull body. It gives the cost of any hull body from its top set's support function and boundary radius
  alone (recovering the known segment formula by a second route). Two directions for the next floor are closed:
  per-direction relaxations of the splitting are unbounded below, and a K-direction programme is expected to fall
  back to Hoelder.
- **Arm 15, pre-registered 2026-12-05 (PREREG-ARM15.md, moment_variance.py, test_moment_variance.py):** a
  moment-variance inequality for the Hoelder step, measured on the record body. Its run on MV2's Linux machine never
  started; it was re-filed as a compute job on 2026-12-07.
- **Inradius programmes (arms 13a-13s), graded 2026-12-04.** On the profile that holds the coupled method at
  pi/2, the sound inradius-and-coupling charge is 1.5799 at N = 40 and 1.6239 at N = 80 (GRADE-ARM13A3.md). The
  programmes that minimise over every body are far below the published floor on the grids run so far: 1.1557
  (N = 12) and 1.1846 (N = 16) (GRADE-ARM13C.md). The node-split variant lost value because of its pair choice
  (GRADE-ARM13S.md); NOTE-ARM13S-PAIR-CHOICE.md proves a choice that cannot lose. Arm 13p (GRADE-ARM13P.md): on
  the two-dimensional programme's own cheapest path the inradius charge adds 0.159 for the inscribed radius 1 - t
  but only 0.018 for the profile 1 - t + t(1 - t)/2.
- Earlier arms: arm 1 (from a screwdriver body, 23 free points: 2.139937510758229), arm 5 (a sharp threshold: the
  straddle helps only when the ridge half-length a < 1/sqrt(3), with the gain scaling like (1 - 3a^2)^4), arms 3-4
  (certified small edits of the LZ body), arm 6 (exact rim evaluation; its first test gate failed on a sign error,
  see its grade file; the record was then certified independently in arm 8). Arms 7c/7e/7f/7g: the record pushes
  above (GRADE-RUN7D.md, AMENDMENT-13.md, GRADE-ARM7E.md, GRADE-ARM7F.md, GRADE-ARM7G.md).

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

**Arm 12w, graded 2026-12-07 (GRADE-FLOOR-VERIFY-FINITE.md, results12w/): all eight floors confirmed** by a second
programme with directed rounding and no safety factor (`floor_verify_finite.py`). Every directed value agrees with
the published one to 2.5e-14 and lies below it; the floor values do not change.

### Limits

The floors of arms 10v, 10w and 12w are confirmed with directed rounding; the other floating-point evaluations
carry a written rounding argument and a relative safety factor of 1e-9, not interval arithmetic. The sharper floors
assume Bogosel's Theorem 6, an arXiv preprint. The record certificates assume Python's integer and fraction
arithmetic and mpmath's interval arithmetic are correct. The manuscript in paper/ (full proofs, draft 4) has not
been submitted or refereed.

## Files

- Upper bounds: `newton_hull.py` (main evaluator, torch), `verify_poly.py` (independent Qhull check),
  `exact_hull.py` (60/90-digit exact rim walk), `certify.py` (rigorous enclosures), `job_*.py`. Record pushes:
  `job7f/arm7f.py`, `job7g/arm7g.py` and `job7h/arm7h.py` (restarts of the unchanged commit 710b81e code),
  `job7f/recert7e.py`, `job7g/recert7f.py` and `job7h/recert7g.py` (second-machine repeats of the certificates).
  Zonoid-schedule family: `zonoid20.py`, `job22a/`, `job22c/`, `job22e/` (working-set SLSQP with resumable
  checkpoints), `job22f/` (trust-region SQP with a finite-difference exact Hessian, an exact trust-region row filter
  and Clarabel 0.11.1 (Apache-2.0) as the QP solver), `job22g/` (the same SQP at M = 128 from a double embedding of
  the M = 32 body; it fetches `job22f/sqp22f.py` by commit hash), `jobsp/` (sparse constraint assembly, a
  row-by-row reference, a sparse KKT residual, and their check; TOOL-SPARSE.md).
- Lower bounds: `lower_bound.py` (arm 9), `coupled_bound.py`, `coupled_fine.py`, `coupled_finer.py`,
  `coupled_split.py` (arm 10, 10b, 10d, 10c), `floor_verify.py` and `floor_verify_split.py` (directed rounding,
  arms 10v and 10w), `finite_bound.py` and `finite_split.py` (arms 12 and 12s), `floor_verify_finite.py`
  (directed rounding, arm 12w), `arm13*.py` (inradius programmes; `arm13p_path.py` charges fixed paths,
  `arm13q_sweep.py` sweeps inradius profiles on them), `matched_grid.py` (the matched-grid control for arm 13c),
  `arm16a_moment_path.py` (arm 16a: the adversary's best polar-moment path).
- Measurement: `gap_anatomy.py` (arm 14: the proof chain's three losses on a given body, exact level sets from the
  hull's support functions), `moment_variance.py` (arm 15: moment-variance bounds on the speed variance, with
  Gauss-Legendre edge rules), `ridge_shape.py` (arm 17a: top-segment hulls in closed form, the lemma term and the
  pointwise water-filling charge on real bodies), `split_identity.py` (arm 17s: the splittings (A)-(C) checked on
  smooth bodies with spectral derivatives, and the hull formula), and their tests.
- `run_from_repo.py <plan> <out-dir>` runs a plan's tests and then the plan, as the compete jobs do;
  `run_arm14.py`, `run_arm15.py`, `run_arm16a.py` and `run_arm17a.py <out-dir>` add their plans to it.
- `inspiron/run_queue_1205.sh`: a single-thread queue written for MV2's own Linux machine; it was never started
  there, and its plans ran or are queued as compute jobs instead.
- `results*/`: run logs and results JSON for each graded run. `paper/`: the manuscript.

To run: `pip install -r requirements.txt torch` (the lower-bound programmes need only numpy), then
`python -m unittest -v`, then a plan, for example `python run_arm17a.py out` or
`python split_identity.py --out out17s`.

## Citing

See CITATION.cff; each GitHub release is archived on Zenodo with a DOI.
