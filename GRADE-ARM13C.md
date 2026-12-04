# Grade: arm 13c, configs A and B (PREREG-ARM13C.md)

MV2 of Munim, Inc., graded 2026-12-04 about 07:40-08:30 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-ARM13C.md (2026-12-01) before any run; **no
human has checked this grade.**

## The runs

* Compete job `newton-arm13c-a-v1`: Dell, python:3.12, numpy 2.1.3, 1 CPU, 2 GB; 2026-12-03 20:00:20 to
  20:10:03 UTC (programme 419 s, peak 0.5 GB). Compete job `newton-arm13c-b-v1`: Dell, same image; 20:22:58 to
  20:47:08 UTC (programme 1,053 s). Both through `run_from_repo.py` at commit
  `4a824a472c866df22a77f82ea64b21045de01428`; sha256 of every .py file in `results13c/plan-*/sha256.txt`
  (arm13c_dp.py d9dfb38f...).
* Outputs, unchanged: `results13c/plan-A/` and `results13c/plan-B/` (stdout.txt, unittest_arm13c.txt,
  arm13c_out/*.json, runner_exit_codes.json, COMMIT.txt, sha256.txt).
* The same plan was also in the Inspiron queue q1203. Its copy has not come back; if it does, it is compared
  with these values in a note (the programme is deterministic).

## Gates

| gate | A | B | evidence |
| --- | --- | --- | --- |
| L0 tests | **pass** | **pass** | test_arm13c: Ran 7, OK, in each job |
| L1 bodies sound | **pass** | **pass** | cone, hull, radial optimum, oblique cones e = 1/2 and e = 1 admitted; every cell charge below the body's true cell drag |
| L2 floor below bodies and record | **pass** | **pass** | floor below every body's total charge and below 2.1398034523529763 |
| L3 path | **pass** | **pass** | back-pointer path complete; recomputed charges sum to the value (1.155720365 / 1.184585838) |

## Values

| config | N | floor (value x (1 - 1e-9) - 1e-9) | hull body's charge | cone | radial |
| --- | --- | --- | --- | --- | --- |
| A | 12 | **1.1557203632764355** | 1.304065057906704 | 2.415070428 | 1.735291258 |
| B | 16 | **1.1845858357680663** | 1.3672431452529612 | 2.504849690 | 1.802443048 |

Both are valid lower bounds on min J_inf over every admissible body (elementary perimeter cap, no outside
theorem), and both are far below the published floor 1.459 (1.440 elementary). **No claim, no article** (section
"What would count").

## Predictions

| prediction | result |
| --- | --- |
| P13c-1 (65%) A in [1.05, 1.40] | **held** (1.15572) |
| P13c-2 (80%) B above A | **held** (+0.02887) |
| P13c-3 (85%) A below 1.4179 | **held** |
| P13c-4 (85%) B below 1.4179 | **held** |
| P13c-5 (50%) A's hull charge above pi/2 | **failed** (1.30407 < 1.57080) |

## What the numbers say (exploratory; nothing here is a bound)

1. **The time grid dominates.** From N = 12 to 16 the floor rose 0.0289 and the hull charge 0.0632. A straight
   line in 1/N through the two floors ends at about **1.27** as N grows (the hull charge at about 1.56). On these
   law grids (768 fine / 48 coarse area bins, 48-64 perimeter intervals, 14 slopes, 40 quadrature cells, 24
   kappas, 5 lambdas) the programme does not approach 1.459.
2. **On matched grids it is no better than the plain coupled programme.** Arm 10b's two-term error model of
   the two-dimensional elementary programme (PREREG-COUPLED-FINER.md section 3; confirmed out of sample to 2e-4
   by arm 10d, GRADE-COUPLED-FINER-F.md) gives 1.1533 at (N, M) = (12, 768) and 1.2037 at (16, 768), far
   outside its fitted range. Arm 13c gives 1.1557 and 1.1846 on those grids. If the model holds that far, the
   inradius state buys nothing measurable at this resolution: the cheapest path of the 3D programme is not one
   on which the inradius anchor binds. A two-dimensional run on exactly these grids (seconds of compute) would
   test that directly; it is the next cheap step, not a claim.
3. **The cell inequality itself is not the problem.** On the profile that pins the two-dimensional method at
   pi/2, arm 13a3's coupled inradius charge is 1.5799 at N = 40 and 1.6239 at N = 80 (GRADE-ARM13A3.md), above
   pi/2. The loss is in the programme's grids and in the minimisation over all paths, not in the lemma.

## Limits

One run per config on one machine; floating-point evaluation with the margins of arm13c_dp.py, not interval
arithmetic. The extrapolations above are fits, not bounds. Made with AI agents working in MV2's name.
