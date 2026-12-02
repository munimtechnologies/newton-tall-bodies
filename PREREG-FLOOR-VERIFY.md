# Pre-registration (arm 10v): the published all-bodies floor re-checked with directed rounding

MV2 of Munim, Inc., 2026-12-02 (written about 18:30-19:30 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file.** Code: `floor_verify.py`;
tests: `test_floor_verify.py`. When this file was committed, neither had been run (the run that wrote them
had no shell), and no output of this arm existed.

## 1. Why

On 2026-12-02 arm 10b (PREREG-COUPLED-FINE.md, GRADE-COUPLED-FINE-B.md) raised the published floor for Newton's
infinite-height problem to **min J_inf >= 1.442** (assuming Bogosel's Theorem 6; computed value
1.4424579358612426 at 400 heights x 64,000 area cells) and **>= 1.426** (elementary perimeter bound;
1.4266600833069074 at 200 x 64,000). The published article lists two limits that this arm can remove:

1. *"Floating-point evaluation with a written rounding-error argument and a relative safety margin of 1e-9,
   not interval arithmetic."*
2. *"The largest grids were computed by one implementation."*

Arm 10v computes the same finite minimum (COUPLED-BOUND.md, Theorem 2 and Lemma 6; unchanged) with a second,
separately written programme in which **every floating-point step errs on the low side**, so its output is a lower
bound for the exact finite minimum without any safety factor.

## 2. What the programme does (floor_verify.py)

* **Cell charge.** Lemma 6 charges a cell [t0, t1] with source index j and target index k
  dt w^3 / min(U_j, t1 w + 2 a_j)^2, w = max(0, a_(j-1) - a_k)/dt. Multiplying out, this is
  drop^3 / min(U_j dt, t1 drop + 2 a_j dt)^2, which increases with the drop (both branches) and decreases with dt.
  It is evaluated at the drop rounded down and dt rounded up, with the numerator rounded down and each piece of
  the denominator rounded up (`charge_lo`).
* **Directed rounding.** IEEE-754 +, -, *, / round to nearest, so the exact result lies between the neighbours of
  the computed double; `dn`/`up` (numpy.nextafter) step to them. Path sums are rounded down.
* **Band.** Its own derivation (`band_v`), with cap 2.0 instead of 1.75 and every quantity rounded up: a
  transition with j - k > B has drop >= (j - k - 1) hmin >= need and charge >= need^3/(dt umax)^2 >= 2.0. The
  band is therefore wider than the published programme's. Values are clipped at the cap after every step (sound:
  every path through an omitted transition costs at least the cap). No state is skipped.
* **Feasibility.** Lemma 6's two necessary conditions, with the published expressions and relative slack 1e-9.
  Rounding errors in the tests are about 1e-16, so no transition feasible in exact arithmetic is removed.
* **Inputs shared with the published programme**: the area grid, the time grid and the perimeter bounds U
  (`coupled_bound.area_grid`, `time_grid`, `U_KINDS`; U is already nudged up by 1e-12). These are the theorem's
  inputs, not part of the minimisation.

## 3. Runs (one compete job, `newton-floor-verify-v1`; plan V)

bogosel (100, 8000); bogosel (400, 64000); elem (200, 64000). All coupled, with constraints. The job first runs
`test_floor_verify` at the same commit (`run_from_repo.py`, plan `floor-verify`).

## 4. Gates (written before any run)

* **V0 (tests).** `test_floor_verify` passes in full in the job, nothing skipped. It checks: dn/up bracket exact
  results of +, -, *, / on 3,000 random pairs (exact rationals); `charge_lo` is below the exact rational charge and
  within 1e-12 of it on 3,000 random transitions over 12 settings; every transition just outside the band has
  exact charge >= 2.0; the programme matches `coupled_bound.dp` within 1e-11 (and is not above it by more than
  1e-13) in all eight settings on two grids; it matches an exact rational brute force over every index path on two
  tiny grids, never above it; the uncoupled programme stays below the exact continuum value 0.92449...
* **V2 (each run).** All `checks` true: the recovered path, recomputed with the published scalar functions, costs
  the value within 1e-11 and not less than it; the path is feasible from index M to 0; the cone, radial optimum and
  A = pi (1 - t) paths are feasible and cost at least the value; the value is at most pi/2 and below the
  certified record, does not hit the cap, and **agrees with the published dp value of the same grid within a
  relative 1e-11** (values in `floor_verify.PUBLISHED_DP`, from results10b/plan-B/stdout.txt).
* **Claim.** If V0 and V2 pass, we state that the published floors 1.442 (Bogosel) and 1.426 (elementary) are
  confirmed by a second programme with directed rounding, and report its values. The article's first limit is
  then replaced by "directed rounding (each IEEE operation bounded by its neighbouring doubles), not interval
  arithmetic", and the second limit is removed, in a dated changelog block. The floor values do not change.
* **If V2 fails** on agreement or a check: nothing is claimed from this arm; the disagreement is reported in the
  grade, investigated in the open, and if it points at the published value, the article gets a dated correction.
  If the directed value of a run is below the published floor (1.442 or 1.426), the published floor is
  corrected to the directed value rounded down, whatever the cause.

## 5. Predictions (exploratory; graded, never used to decide the claim)

* **PV1** (80%): all three values agree with the published dp values within a relative 1e-12.
* **PV2** (95%): `confirms_1.442` and `confirms_1.426` are both true.
* **PV3** (65%): the (400, 64000) run takes less than 1,800 s on the job machine (dp_fast took 334 s).
* **PV4** (85%): the directed value is below the published dp value in every run (directed rounding should
  only lower it), by less than a relative 1e-12.

## Prior work

The floor being checked is MV2's own (COUPLED-BOUND.md; published 2026-12-01, raised 2026-12-02). Searches on
2026-12-02 about 18:20-18:40 UTC ("lower bound minimal resistance Newton problem infinite height convex body";
"Newton's problem of least resistance arXiv 2026 new bound"; "least resistance Newton dual lower bound level
sets perimeter area convex bodies"; "Lokutsievskiy Zelikin infinite height Newton aerodynamic problem minimum
estimate"; "Newton minimal resistance problem dynamic programming certified lower bound directed rounding") found
no other lower bound for the infinite-height minimum and no certified computation of one. The newest related paper,
Lokutsievskiy and Plakhov, arXiv:2608.17783 (v2 16 Sep 2026), treats a two-dimensional oscillating body with fixed
area, not this problem. Directed rounding with nextafter is a standard technique; its use here is routine
engineering, and the point of the arm is to make MV2's own published floor more trustworthy.
