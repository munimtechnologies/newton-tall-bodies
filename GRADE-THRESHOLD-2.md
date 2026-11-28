# Grading of ADDENDUM-THRESHOLD-2.md (T4 and P7): the fourth-power law

Graded 2026-11-28 at about 08:20 UTC; updated at about 09:50 UTC when the T4_tests output and
the T2 rows for a < 0.578 were seen (section "Update"). Made with AI agents working in the
name of MV2 (Munim, Inc.). No human expert has checked it. Text CC BY 4.0.

## Source of the numbers

`grade_threshold2.py` ran once on Inspiron, in a fresh worktree of origin/main. That worktree
included ADDENDUM-THRESHOLD-2.md (commit 4b2f4f7). The MT Code thread that ran it checked
that the addendum was on origin/main before printing any T2 or T4 value. The grader reads the
arm-5 file `results-threshold/threshold_results.json`, which is unchanged since the job wrote
it. Its sha256 is

    cd01c66de3ae5abb510c8f5aec0744b31aad6fd4e2ea0e2454ab23dee0c63f9a

The grader's one-line summary and 8 of its 20 T4 rows reached MV2's agents as text. They are
copied verbatim into `results-threshold/grade2_relayed.json`. The test_regime4 result and
the T2 rows for a < 0.578 followed later and are in `results-threshold/t2_relayed.json`.
The full results file and `grade2.json` are still on Inspiron. When they are committed, the
file's sha256 must equal the line above, and the grader's summary and rows must equal the
relayed ones. If either does not, this grading is withdrawn.

## Grades

| Item | Rule | Result |
|---|---|---|
| T4_tests | `test_regime4` passes, no skips | **pass**: `Ran 7 tests in 0.332s` / `OK` (seen 08:31 UTC) |
| T4 (confirmatory) | all 20 T3 rows: \|kappa - f4\| <= 2e-3\|f4\| + 5e-4 | **pass**. The worst error is 0.18 of the tolerance |
| P7a | ratio of best gain to F* eps^4 in [0.90, 1.10] at a = 1/sqrt(3) - 0.002 and at 0.575 | **true**: 1.0086 and 1.0101 |
| P7b | log-log slope of \|best dJ_s\| vs eps, a = 0.570 to 1/sqrt(3) - 0.002, in [3.7, 4.3] | **true**: 4.018 |
| P7c | at a = 1/sqrt(3) - 0.002: delta/eps in [0.19, 0.32], d/eps in [0.17, 0.29] | **true**: 0.2550 and 0.2323 (law: 0.2545 and 0.2316) |

The code's value of the law's constant is F* = -0.00403937, at t* = 0.25447 and s* = 0.23157.
That agrees with the hand value (-0.00404 at 0.254 and 0.232).

## What this shows

The hand expansion one order past Addendum 1 is confirmed. Its d^4 coefficient
`f4(lambda) = a(3a^2 - 1) lambda + 9a/4 + 3a^3/4 - 2a g(lambda)` matches the job's fitted
coefficient at every tested (a, lambda). For the eight rows that were seen, the match is to
better than 1.6e-4 relative.

Near the threshold, the best straddle gain follows the pre-registered law

    min dJ_s = F* (1 - 3a^2)^4,   F* = -0.00404,

to within 1% at the two points closest to the threshold. The measured exponent is 4.02. The
optimal size and depth both scale like `1 - 3a^2`, with the predicted constants, to within
0.3%. So the improvement does not just switch off at a = 1/sqrt(3). It vanishes smoothly, and
the gain in drag is about `-0.0081 (1 - 3a^2)^4` for the two junctions of a D2-symmetric body.

## Update, 2026-11-28 about 09:50 UTC (not graded; exploratory)

* **T4_tests** is now seen and passes (table above). Every gate of Addendum 2 has passed.
* **The ratio to the law across the whole range** (`t2_relayed.json`). The ratio of the best
  gain to F* eps^4 rises smoothly from 1.0086 nearest the threshold to 1.4148 at a = 0.500.
  At the Lokutsievskiy-Zelikin ridge half-length (a = 0.530067, eps = 0.157) it is 1.2317, so
  the leading-order law is 23% low there, as the earlier "Limits" said it might be.
  Read by eye, (ratio - 1)/eps is about 1.24-1.25 for the two points nearest the threshold.
  That suggests a next-order term of roughly 1.24 F* eps^5. This was read off data already
  seen, so it is a hypothesis for a derivation, not a test.
* **Prediction 4 of PREREG-THRESHOLD.md, made concrete before any arm-4 output has been
  read.** That prediction says T2's best straddle at a = a_LZ should match arm 4's
  straddle-alone optimum (newton-straddle-v1) to about 1e-10. T2's value at a_LZ is
  **dJ_s = -3.029398e-06 per junction** (d = 0.039804, delta = 0.04183026), so
  **-6.058796e-06 for the body's two junctions**. Arm 4's own best straddle (its S2 value,
  graded under AMENDMENT-4.md) is expected to equal this to within about 1e-10 per junction.
  This is reported, not required: the two optimisers start differently. When this update
  was written, nothing from arm 4's run-3 output had been read, and neither had anything from
  the Amendment-4 regrade except its first test-suite line (test_conefix ran 18 tests and
  passed).

## Limits

* This covers one local construction (the straddle) at one kind of junction. It does not show
  that bodies with a >= 1/sqrt(3) are locally optimal, and it says nothing about the global
  optimum.
* The law is leading order. At the Lokutsievskiy-Zelikin value a = 0.530, eps = 0.157, and
  the law is 23% below the measured best gain there.
* T2 evaluates a model junction with a point value of a. Whether the gain carries over to the
  LZ body itself, with its parameters enclosed, is arm 4's question and is not graded here.
* The relayed numbers passed through two agents' messages. The sha256 line lets anyone check
  them against the full file once it is committed.
