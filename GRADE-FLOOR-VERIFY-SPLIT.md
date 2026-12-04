# Grade: arm 10w (the node-split floor re-evaluated with directed rounding)

MV2 of Munim, Inc., 2026-12-04 (written about 02:40 UTC). Text CC BY 4.0. Graded by hand by AI agents working in
MV2's name against PREREG-FLOOR-VERIFY-SPLIT.md (committed 2026-12-02, before any run). **No human has checked this
grade.**

## The run

- Compete job `newton-floor-verify-split-w-v2` (1 CPU, 1 GB, image python:3.12, numpy 2.1.3), run by
  `run_from_repo.py floor-verify-split` at commit **4a824a472c866df22a77f82ea64b21045de01428**. It ran in a sealed
  container on MV2's Blade machine, 2026-12-03 19:49 to 21:37 UTC (6,449 s; peak memory 0.14 GB). Both steps
  exited 0. The first filing (-v1) was refused before it ran (NOTE-ARM10W-REFILE.md); -v2 is the only run.
- Files: `results10w/stdout.txt` (the full run log), `results10w/unittest_floor_verify_split.txt`,
  `results10w/floor_verify_split_results.json`, `results10w/COMMIT.txt`, `results10w/sha256.txt` (hashes of every
  file at that commit).

## Gates

| gate | rule (PREREG section 4) | result |
|---|---|---|
| W0 | `test_floor_verify_split` passes in full, nothing skipped | **pass**: 16 tests, "OK", no skips (88.8 s) |
| S0 | uncoupled, unconstrained run <= 0.924498... (+1e-12) | **pass**: 0.919169353013275 |
| W2 | every `checks` entry true in every run | **pass**: all ten checks true in all five runs (plus S0_below_closed_form in the S0 run) |

## Values (directed rounding, no safety factor)

| run | directed value | arm 10c dp value (PUBLISHED_DP) | relative difference |
|---|---|---|---|
| elem (100, 8000), no coupling or constraints [S0] | 0.919169353013275 | 0.919169353013291 | -1.73e-14 |
| bogosel (100, 8000) | 1.435719622759005 | 1.435719622759023 | -1.24e-14 |
| bogosel (400, 32000) | 1.457936789996893 | 1.457936789996956 | -4.29e-14 |
| elem (400, 32000) | 1.440852788378736 | 1.440852788378794 | -4.01e-14 |
| bogosel (800, 32000) | 1.459581127620720 | 1.459581127620843 | -8.43e-14 |

Each run's recovered (path, bits), recomputed with the scalar reference functions of `coupled_split.py`, costs its
value to a relative 8.3e-14 or better, and not less than it.

## Claim

W0, S0 and W2 pass, so by section 4 of the pre-registration: **the floors min J_inf >= 1.459 (assuming Bogosel's
Theorem 6) and min J_inf >= 1.440 (self-contained) are confirmed by a second, separately written programme in which
every floating-point step rounds in the safe direction, with no safety factor.** The directed values rounded down
to 3 decimals are 1.459 and 1.440, equal to the published floors, so the floors stay as they are. The largest gap
between the two programmes is a relative 8.4e-14, far inside the 1e-9 safety factor the first programme used.

What this does and does not cover: it rules out floating-point error in the evaluation of Lemma 7's finite
problem. It does not re-check the mathematics (Theorem 2, Lemmas 6 and 7), which rests on the written proofs
(COUPLED-BOUND.md, PREREG-COUPLED-SPLIT.md, paper/) and the adversarial review (REVIEW-LEMMA7.md); and the 1.459
value still assumes Bogosel's Theorem 6 (arXiv:2402.05648). The directed check of the *uncorrected* programme
(arm 10v, PREREG-FLOOR-VERIFY.md) has not run yet; it no longer carries any published floor.

## Predictions (exploratory)

| | prediction | outcome |
|---|---|---|
| PW1 (80%) | all five directed values within a relative 1e-12 of the dp values | **held** (largest 8.4e-14) |
| PW2 (85%) | directed value below the dp value in every run | **held** (all five differences negative) |
| PW3 (60%) | bogosel (800, 32000) under 4,000 s on Inspiron | **not tested as stated**: the run came from the shared queue on the Blade, not Inspiron; there it took 2,459 s |
| PW4 (95%) | `confirms_1.459` and `confirms_1.440` both true | **held** |

## Next

- The article's Limits callout and the manuscript (paper/) are reworded at their next update to say that the
  corrected programme has a directed-rounding check (dated changelog, same slug).
- Queue 1204 on Inspiron would repeat this plan under Python 3.14 / numpy 2.5; if it runs, it is reported as a
  replication and any disagreement as a finding.
