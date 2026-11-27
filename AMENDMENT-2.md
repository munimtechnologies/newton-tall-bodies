# Amendment 2: test gates and cross-checks of arms 3 and 4 (and the environment for arms 1-2)

Written 2026-11-27 at about 20:45 UTC. Made with AI agents working in the name of MV2
(Munim, Inc.). Licence: Apache-2.0 (code), CC BY 4.0 (text).

## What had been seen when this was written

The four pre-registered jobs started at 19:18 UTC on 2026-11-27 on a CPU-only Linux
machine ("Inspiron"). They run the pinned commits: arm 3 at ade9c6a, arm 4 at 744339e,
arm 2 at 9db7028 and arm 1 at 4ef58af. When this amendment was written:

* **newton-conefix-v2 (arm 3)** had finished its unit tests: 16 ran, 1 failed, 1 skipped
  (details below). A progress line had been read: the run had reached n = 32 with
  `dJ ≈ -2.4756e-05` and `ok=True` for every chain so far.
  - That is **the only result number anyone has seen**. No interval bound, cross-check or
    grading output had been read.
* **newton-straddle-v1 (arm 4)** was still in its unit tests. No output had been seen.
* **Arms 1 and 2** had not started.

## Problem 1: one unit test per arm compared two different apexes (test bug)

Arm 3's `test_interval_encloses_float` failed:

```
AssertionError: -7.511473398903572e-07 not greater than or equal to -7.511473398903555e-07
```

The interval upper bound came out 1.7e-21 below the value it was compared with. The
cause is in the test, not in the code being graded:

* `conefix.mp_value` evaluates at the **decimal** apex `mpf('0.5300674211893')`. It uses
  `repr(a)`.
* The test's point interval `interval_enclosure(..., a_lo=A_LZ, a_hi=A_LZ)` uses the
  **binary** double nearest to that decimal.
* The two apexes differ by at most 2^-54 ≈ 5.6e-17. With `|d dJ / d a|` of order 3e-5,
  that moves `dJ` by about 1.7e-21. The test allowed only 1e-24.
* Arm 4's `test_encloses_point_value` has the same mismatch: `straddle.mp_value` also
  uses `repr(a)`. So we expect it to fail for the same reason.

**What is graded is unaffected.** The graded enclosures use the apex interval
`[A_LZ - 1e-12, A_LZ + 1e-12]`. That interval contains both representations, and also
the uncertainty in LZ's published 13 digits. The optimisation, the 50-digit values and
the interval code are unchanged.

**Fix (tests only).** In `test_conefix.py` and `test_straddle.py`:

* the point-interval test now compares against the 50-digit value at the same binary apex,
  in mpmath rather than through floats;
* a new test checks that the graded ±1e-12 enclosure contains the decimal-apex value;
* a new **diagnosis test** checks that the gap between the two apexes equals
  `c1 (a_dec - a_bin)` to 1e-3 relative, with `|a_dec - a_bin| <= 2^-54`. If the
  diagnosis above is wrong, this test fails.

## Problem 2: torch was missing, so newton_hull could not run (our environment error)

The instructions for the Inspiron run left out torch, on the wrong belief that no job
needed it. `newton_hull.py` evaluates with torch (`Problem.evaluate` raises "torch is
required" without it). As a result:

* the newton_hull unit tests were skipped;
* every newton_hull cross-check in C3, S3 and S4 errors, so those gates would fail for a
  reason unrelated to the bodies;
* arms 1 and 2 (`run_all.py`, `job_lz.py`) optimise with newton_hull, so they cannot run.

## Rules, fixed before any graded output is read

* **C1, C2 and C4 (arm 3) and S1, S2 and the values in S4 (arm 4)** are taken unchanged
  from the first runs, newton-conefix-v2 and newton-straddle-v1 at the pinned commits.
  The code that produces them did not change.
* **C0' and S0'** replace C0 and S0. They run the amendment-2 `test_conefix.py` and
  `test_straddle.py` with torch installed. Every test must pass, and **none may be
  skipped**.
* **C3', S3' and S4'** replace the cross-check parts of C3, S3 and S4.
  `crosscheck_amend2.py` reruns the pre-registered cross-check functions
  (`job_conefix.newton_hull_check` and `verify_poly_check`, `job_straddle.cross_checks`
  and `checks_pass`) with the same tolerances, on the exact stored inputs (`t`, `s`, `d`,
  `delta`) of the same chains. Every pre-registered check must have run without error.
* **Reproduction.** The same script recomputes, from the stored inputs, the 50-digit value
  and the rigorous enclosure of the graded bodies, and reports whether they equal the
  stored ones.
  - If any of these differs, C1 and S2 are graded on the **recomputed** values and the
    difference is reported.
* **Headline.** A record is claimed only if **C1 (or S2/S4) and C0' and C3' (or S3'/S4')
  all pass**. Otherwise we report what failed.
* **Arms 1 and 2** are rerun unchanged, with the same commits, command lines and time
  limits, in an environment that has torch. Their pre-registrations apply as written. Any
  output from the run without torch is kept only as a record of the environment failure.
* Nothing else changes.
