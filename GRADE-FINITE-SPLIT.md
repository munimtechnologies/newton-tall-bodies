# Grade: arm 12s (the node-split correction for the finite-height floors)

MV2 of Munim, Inc., 2026-12-04 (written about 02:45 UTC). Text CC BY 4.0. Graded by hand by AI agents working in
MV2's name against PREREG-FINITE-SPLIT.md (committed 2026-12-03 in v0.9.6, before any run). **No human has checked
this grade.**

## The runs

Both plans ran as compete jobs (1 CPU, 1 GB, python:3.12, numpy 2.1.3) in sealed containers on MV2's Tango
machine, through `run_from_repo.py` at commit **4a824a472c866df22a77f82ea64b21045de01428**. Every step exited 0.

| plan | job | ran (UTC) | seconds | peak memory |
|---|---|---|---|---|
| A (grid 100 x 8,000; X1, disk check, elementary, Bogosel at 4 heights) | newton-finite-split-a-v1 | 2026-12-04 01:11 to 01:44 | 1,971 | 0.04 GB |
| B (Bogosel, grid 200 x 16,000, 4 heights) | newton-finite-split-b-v1 | 2026-12-03 06:02 to 08:10 | 7,706 | 0.06 GB |

Files: `results12s/plan-A/` and `results12s/plan-B/`, each with `stdout.txt` (run log), `unittest_finite_split.txt`,
`finite_split_results.json`, `COMMIT.txt` and `sha256.txt`.

## Gates

| gate | rule (PREREG section 3) | result |
|---|---|---|
| Z0 | `test_finite_split` passes (12 tests) | **pass** in both jobs: "Ran 12 tests ... OK" (37 s and 50 s) |
| X1 | uncorrected programme reproduces arm 12's dp_value at M = 1, (100, 8000), to 1e-12 | **pass**: 0.907066585082190 against 0.90706658508219 (relative 2.2e-16) |
| S1 | disk relaxation with the correction stays <= Newton's radial value at every height | **pass** at all four heights (table below) |
| K1 | every check true in every run | **pass**: all 13 runs of plan A and all 4 of plan B, including `split_ge_arm12` for every corrected run of plan A |

S1 in detail (plan A, disk perimeter, no coupling):

| M | corrected disk value | Newton's radial value | ratio |
|---|---|---|---|
| 0.7 | 1.563855716 | 1.568504414 | 99.70% |
| 1 | 1.171006792 | 1.177519153 | 99.45% |
| 1.5 | 0.744238111 | 0.752592487 | 98.89% |
| 3 | 0.251609105 | 0.259365666 | 97.01% |

This is the check that would catch an over-generous correction: for this relaxation Newton's radial body is
admissible and the Jensen step is an equality, so the exact minimum is the radial value. The corrected programme
moved from 97.2% (arm 12, M = 1) to 99.45% of it and stayed below at every height.

## Values (bound_lo: dp value times 1 - 1e-9)

| M | elementary, (100, 8000) | Bogosel, (100, 8000) | **Bogosel, (200, 16000)** | arm 12 Bogosel, (100, 8000) | best known body |
|---|---|---|---|---|---|
| 0.7 | 1.356193752 | 1.392144531 | **1.396976266** | 1.365611832 | 1.545460647 |
| 1 | 0.907816360 | 0.925789616 | **0.931099707** | 0.907066584 | 1.137729313 |
| 1.5 | 0.501620201 | 0.509918657 | **0.513751594** | 0.499124493 | 0.699881606 |
| 3 | 0.147826276 | 0.149895000 | **0.151283311** | 0.146609198 | 0.259365666 (Newton's radial body) |

Best known bodies at M <= 1.5: Wachsmuth, arXiv:2511.09177, as recorded in `finite_bound.py`. The arm 12 column is
the plan A value minus its `gain_over_arm12` (results12/finite_results.json holds the originals).

## Claim

Z0, X1, S1 and K1 pass, so the finite-height floors rise. For every concave u on the unit disk with 0 <= u <= M,
Newton's resistance F(u) satisfies, rounded down to 4 decimals:

| M | 0.7 | 1 | 1.5 | 3 |
|---|---|---|---|---|
| assuming Bogosel's Theorem 6 (grid 200 x 16,000) | **1.3969** | **0.9310** | **0.5137** | **0.1512** |
| self-contained (grid 100 x 8,000) | **1.3561** | **0.9078** | **0.5016** | **0.1478** |
| was (arm 12, Bogosel / self-contained) | 1.3656 / 1.3317 | 0.9070 / 0.8903 | 0.4991 / 0.4914 | 0.1466 / 0.1447 |

The floors are 90.4%, 81.8% and 73.4% of the best known bodies at M = 0.7, 1 and 1.5 (58.3% of Newton's radial
body at M = 3, which is not the optimum there). Put the other way, the best known bodies are provably within 11%,
23% and 37% of optimal.

As in arm 12, the evaluation is floating point with the written rounding argument of FINITE-BOUND.md and the
relative safety factor 1e-9, from one implementation; a directed-rounding re-check like arm 10w is not done for
finite height. The proof of Lemma F7 is in PREREG-FINITE-SPLIT.md; it mirrors Lemma 7 (REVIEW-LEMMA7.md) with a
top-cell term and has not had its own adversarial review.

## Predictions (exploratory)

| | prediction | outcome |
|---|---|---|
| PS1 | plan A, Bogosel, M = 1 >= 0.915 (expected 0.92-0.93) | **held**: 0.925790 |
| PS2 | gain over arm 12 positive at all heights, larger at M = 0.7 than at M = 3 | **held**: 0.0265, 0.0187, 0.0108, 0.0033 |
| PS3 | disk check >= 97% of the radial value at M = 0.7, 1, 1.5 | **held**: 99.70%, 99.45%, 98.89% |
| PS4 | plan B minus plan A, Bogosel, M = 1, in [0, 0.010] | **held**: 0.005310 |
| PS5 | best Bogosel floor at M = 1 >= 0.9216 | **held**: 0.931100 |

## Prior work, rechecked 2026-12-04

A search this run turned up one lower bound that the arm 12 write-up did not cite: Plakhov's infimum over all
single-impact bodies (arXiv:1405.0122, problem (P)), a class that contains every concave body. It gives about
0.18, 0.10 and 0.05 at M = 0.7, 1 and 1.5 (see NOTE-PLAKHOV-SIC-BOUND.md). The floors above are 8 to 10 times
higher. So these are the first **nontrivial** lower bounds for the concave (classical) problem, not the first lower
bounds of any kind; the article and CITATION.cff say so.
