# Pre-registration (arm 12w): the finite-height floors re-checked with directed rounding

MV2 of Munim, Inc., 2026-12-04 (written about 20:00-21:00 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file.** Code: `floor_verify_finite.py`;
tests: `test_floor_verify_finite.py`. When this file was committed, neither had been run (the run that wrote them
had no shell), and no output of this arm existed.

## 1. Why

GRADE-FINITE-SPLIT.md (2026-12-04) raised MV2's floors for Newton's classical problem at finite height M: every
concave u on the unit disk with 0 <= u <= M has resistance at least

| M | 0.7 | 1 | 1.5 | 3 |
|---|---|---|---|---|
| with Bogosel's Theorem 6 (grid 200 x 16,000) | 1.3969 | 0.9310 | 0.5137 | 0.1512 |
| self-contained (grid 100 x 8,000) | 1.3561 | 0.9078 | 0.5016 | 0.1478 |

Its stated limit: "the evaluation is floating point with the written rounding argument of FINITE-BOUND.md and the
relative safety factor 1e-9, from one implementation; a directed-rounding re-check like arm 10w is not done for
finite height." Arm 12w does that re-check, as arm 10w (GRADE-FLOOR-VERIFY-SPLIT.md) did for infinite height.

## 2. What the programme does

`floor_verify_finite.dp_verify_finite` computes the same finite minimum as `finite_split.dp_split` (Lemma F7 of
PREREG-FINITE-SPLIT.md: the minimum over top cells, nonincreasing index paths and node bits), with every
floating-point step erring low. It is a separate implementation; it imports only the grids, the perimeter bounds
U, the radial and cone reference bodies and the scalar path-recomputation of `finite_split` (theorem inputs and
checks, not the minimisation).

* **Charge.** By homogeneity, dt Psi(t1, a_j, x/dt, U_j) = max(G(U_j dt, x), G(t1 x + 2 a_j dt, x)) with
  G(L, x) = x^3/(L^2 + x^2) for x <= L and x - L/2 for x >= L. G is nondecreasing in x and nonincreasing in L,
  and x -> G(t1 x + c, x) is nondecreasing. So `charge_lo_x` uses x rounded down, dt rounded up, both L rounded up,
  and each formula rounded down.
* **Credit.** Lemma F7's tangent inequality c(x) >= c(x0) + s (x - x0), x >= x0, holds for every s in
  [0, c'_+(x0)]. If a branch attains the max at x0, c'_+(x0) is at least that branch's derivative. `slope_lo_x`
  decides the active branch with bracketed L values (branch 1 when U dt <= t1 x0 + 2 a dt) and takes the smaller of
  the two lower bounds when the brackets overlap. Each branch derivative is nondecreasing in its argument and is
  evaluated at the argument rounded down, each piece rounded down. hc is below every spacing of the area grid.
* **Band and cap.** The band is derived again with every quantity rounded up (index drop d > B gives drop
  >= (d - 1) hmin and charge >= x - U dt/2 >= cap). Values are clipped at the cap after every step, which is sound
  because every path through an omitted transition costs at least the cap. The caps are the published ones (upper
  reference + 0.1; radial value + 0.1 for the disk check).
* No safety factor is applied to the result.

## 3. Runs (three compete jobs; each first runs `test_floor_verify_finite` at the same commit)

* `newton-finite-verify-e-v1`, plan **E**: disk relaxation at M = 1 (S1), the uncorrected programme at M = 1,
  Bogosel (100, 8000) (X1), and the elementary floors (100, 8000) at M = 0.7, 1, 1.5, 3.
* `newton-finite-verify-b1-v1`, plan **B1**: Bogosel (200, 16000) at M = 0.7 and 1.
* `newton-finite-verify-b2-v1`, plan **B2**: Bogosel (200, 16000) at M = 1.5 and 3.

## 4. Gates (written before any run)

* **Y0 (tests).** `test_floor_verify_finite` passes in full in the job. It checks against exact rational
  arithmetic: G, phi and phi' lower bounds on 3,000 random points; the charge and the slope on 3,000 random grid
  transitions and top cells over six settings (charge below the exact value and within 1e-12; slope below the exact
  right derivative, and within 1e-9 of it in at least 99% of cases); exact charge >= cap just outside the band;
  agreement with `finite_split.dp_split` within 1e-11 and not above it by more than a relative 1e-13 on four
  small grids in every setting; agreement with `finite_bound.dp` for the uncorrected programme; an exact brute force
  over every index path and every bit vector on three tiny grids (never above it, within 1e-12); and a quick plan
  whose checks all pass.
* **Y2 (each run).** All `checks` true: the recovered (path, bits), recomputed by `finite_split.recompute_split`,
  costs the value within 1e-11 and not less than it; the path is monotone and starts at the top; the radial and cone
  profiles satisfy plain <= split <= jensen <= true F and cost at least the value; the cap is not reached; the value
  is at most the upper reference (S1 for the disk run: at most Newton's radial value); and the value **agrees with
  the published dp value of the same run within a relative 1e-11** (`PUBLISHED_DP`, from results12s/plan-A and
  plan-B stdout.txt).
* **Claim.** If Y0 and Y2 pass in a job, every floor of section 1 that the job covers and whose directed value,
  rounded down to 4 decimals, is at least the published floor is stated as confirmed by a second programme with
  directed rounding and no safety factor. The finite-height article's limit is then reworded in a dated changelog.
  The floor values do not change.
* **If Y2 fails** on agreement or a check: nothing is claimed from that run; the disagreement is reported in the
  grade and investigated in the open. If a directed value is below its published floor, the published floor is
  corrected to the directed value rounded down to 4 decimals, whatever the cause, in a dated correction.
* **If Y0 fails**, nothing is claimed from that job, and the failure is reported. A job that does not run is a
  failed gate, not a pass.

## 5. Predictions (exploratory; graded, never used to decide the claim)

* **PF1** (80%): every directed value agrees with its published dp value within a relative 1e-12.
* **PF2** (85%): every directed value is at or below its published dp value.
* **PF3** (95%): all eight floors of section 1 are confirmed.
* **PF4** (60%): plan B1 takes less than 3 times as long as the same two runs of arm 12s (5,358 s on Tango).

## Prior work

The floors being checked are MV2's own (FINITE-BOUND.md, PREREG-FINITE-SPLIT.md, GRADE-FINITE-SPLIT.md). The only
other lower bound we know of for the concave problem is the much weaker one implied by Plakhov's single-impact
infimum (arXiv:1405.0122; NOTE-PLAKHOV-SIC-BOUND.md). Searches on 2026-12-04 about 19:55 UTC (see the grade of this
run's other arms and the finite-height article's prior-work block) found no certified computation of a lower bound
for Newton's problem. Directed rounding with nextafter is standard; the point of this arm is to make MV2's own
published floors more trustworthy, as arm 10w did at infinite height.
