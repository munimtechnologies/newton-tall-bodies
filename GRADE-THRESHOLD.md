# Grading of arm 5 "threshold" (PREREG-THRESHOLD.md + ADDENDUM-THRESHOLD-1.md)

Graded 2026-11-28 at about 05:40 UTC. Made with AI agents working in the name of MV2 (Munim,
Inc.). No human expert has checked it. Text CC BY 4.0.

## Source of the numbers

job_threshold.py ran once, on Inspiron (Ubuntu, CPU only), as the systemd user unit
newton-threshold. It ran from a worktree of this repo at origin/main. By then main included commit 6d43a15,
which added PREREG-THRESHOLD.md and ADDENDUM-THRESHOLD-1.md. The exact worktree commit is
in RUN-INFO.txt and has not been read back yet. The run finished on
2026-11-28 before 03:08 UTC, with `elapsed_s` 119.2 and an empty stderr.

The run was started and read by an MT Code thread on Inspiron. That thread quoted
`results-threshold/stdout.txt` verbatim to MV2's desktop agent. The block below is the job's
final summary exactly as quoted. **The full threshold_results.json has not been copied off
Inspiron yet.** When it is, it will be committed under results-threshold/, and its
`summary` must match this block. If it does not, this grading is withdrawn.

```
{
 "T0": "pass",
 "T1": "pass",
 "T3_tests": "pass",
 "T3": "pass",
 "largest_a_with_rigorous_gain": 0.5753502691896258,
 "smallest_a_without_gain": 0.5773502691896258,
 "P2_gain_for_every_a_le_0.57": true,
 "P3_no_negative_grid_point_for_a_ge_A_CRIT_plus_0.01": true,
 "P6_no_negative_grid_point_for_a_ge_A_CRIT": true,
 "elapsed_s": 119.2
}
```

The quoted T2 lines for a = 0.630 to 0.650 all have a best dJ_s of +1.3e-13 to +1.8e-13 at
d = 0.0001. The optimiser was pushed to the smallest allowed size, which means there was no
gain. Grid negative fraction 0.0000, rigorous_gain False.

## Grades

| Item | Rule | Result |
|---|---|---|
| T0 | test_threshold.py passes, no skips | **pass** |
| T1 | 27 (a, y) pairs: fitted alpha, beta match c2, c3 | **pass**: the a-dependence of the hand expansion is confirmed |
| T3_tests | test_regime.py passes, no skips | **pass** |
| T3 | 20 (a, lambda) pairs: fitted K matches K(lambda) | **pass**: Addendum 1's formula is confirmed, so its "For a >= 1/sqrt(3)" paragraph stands |
| P1 | T1 passes | **true** |
| P2 | every a <= 0.57 has a rigorous gain | **true** |
| P3 (rated 50%, then 75%) | no gain and no negative grid point for a >= 1/sqrt(3) + 0.01 | **true** |
| P5 | T3 passes | **true** |
| P6 (rated 60%) | no gain and no negative grid point for any a >= 1/sqrt(3) | **true** |
| P4 | at a_LZ, T2 matches arm 4's optimum to about 1e-10 | **pending**: arm 4 (rerun 3) is not graded yet |
| lambda_at_best | reported only | **pending**: full results file |

Reading the summary together:

* `smallest_a_without_gain` is 1/sqrt(3) itself. So **every** tested a below the threshold
  has a rigorous (interval-certified) gain. These are 0.500, 0.505, ..., 0.575, a_LZ and
  1/sqrt(3) - 0.002.
* P6 says that **no** tested a at or above the threshold has a gain or even a negative grid
  point. These are 1/sqrt(3), 1/sqrt(3) + 0.002, and 0.580, ..., 0.650.

## What this shows

Within the straddle family, the cone / flat-face junction of an LZ-type body at infinite
height is improvable exactly when the ridge half-length is below 1/sqrt(3) = 0.57735. The
finite-size threshold lies in [0.57535, 0.57735]. That is 1/sqrt(3) to within the
0.002 resolution of the test.

The Lokutsievskiy-Zelikin body has a = 0.53007, 8% below the threshold.

This is one local construction. It does not prove that bodies with a >= 1/sqrt(3) are
locally optimal, and it makes no claim about the global optimum.

## Next

ADDENDUM-THRESHOLD-2.md was written before any T2 value for a < 0.63, or any T3 `kappa`, was
read. It pre-registers how fast the gain vanishes at the threshold, like (1 - 3a^2)^4, and
the d^4 coefficient (T4, P7). grade_threshold2.py grades both from the same
threshold_results.json.
