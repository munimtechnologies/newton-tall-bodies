# Grade of the run-3 record attempt (arms 1-4), under AMENDMENT-4.md

Written 2026-11-28 at about 17:20 UTC by an AI agent working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. No human expert has checked any of this.

## What was read, and when

* The Amendment-4 regrade (`inspiron/run4.sh`, systemd user unit newton-run4) ran on Inspiron
  from 08:28:51 to 11:47:54 UTC on 2026-11-28, exit 0. `grade_run3.py` ran at 11:47:52-53 UTC
  and applied the frozen rules mechanically.
* Its outputs were copied to MV2's desktop at about 14:30 UTC. This agent first read
  `results4/grade_stdout.txt` at about 16:45 UTC, then `grade_run3.json`, the regrade's test log,
  and **for the first time** the run-3 summaries of arms 1 and 2
  (`results3/newton-tall-v1/summary.json`, `results3/newton-lz-v1/summary.json`). Those had been
  public in the repo since v0.2.2 (14:36 UTC) but nobody working for MV2 had read them
  (NOTE-RUN3-READ.md).
* Nothing was rerun or changed. Every verdict below is the grader's or the job's own.

## Verdicts

| arm | pre-registration | headline verdict | value |
|---|---|---|---|
| 1 (free, screwdriver start) | PREREG.md + AMENDMENT-1.md | **P1 record: pass** | J_inf = 2.139937510758229 (run jinf-k2-s2), independent check differs by -1.8e-13 |
| 2 (LZ class, then free) | PREREG-LZ.md | **P1L record: pass** | J_inf = 2.139803452352976 (run lz-free-s0), independent check differs by -2.7e-15 |
| 3 (cone chains) | PREREG-CONEFIX.md + amendments 1-4 | not claimable | C1 pass (4 dJ <= -9.9026e-05, interval-certified), C3' fail |
| 4 (straddle) | PREREG-STRADDLE.md + amendments 2-4 | not claimable | S2 pass (2 dJ_s <= -6.0588e-06), S3' pass, **S0' fail**; S4' fail |

The best published value is J_inf = 2.140225047120 (Lokutsievskiy-Zelikin, LZ). Arm 2's body is
**4.2159e-4 below it**; arm 1's is 2.8754e-4 below it.

### Arms 1 and 2 (records under their own rules)

* AMENDMENT-3.md: "PREREG-LZ.md (arm 2) and PREREG.md + AMENDMENT-1.md (arm 1) apply as
  written". P1 / P1L need the best body at or below 2.140225047120 - 1e-6 **and** the
  independent polyhedral check (`verify_poly.py`, no shared code with the exact evaluator)
  agreeing within 1e-7. Both pass, by margins of about 3e-4 and 1e-6 to 1e-8 of the tolerance.
* Arm 2's validation passed too: no class-E_1 body went below LZ (P0a), and its two E_1 chains,
  which approximate the LZ body by points, extrapolate to 2.140225047058 and 2.140225046644,
  within 6.2e-11 and 4.8e-10 of LZ's published value (P0b, P0c). That checks the evaluator and
  our normalisation against an independent published number.
* Arm 1's validation at finite height (P3) **failed**: at M = 1.0 and 1.5 our optimiser stayed
  2.2e-4 and 1.3e-2 above Wachsmuth's values. PREREG.md says P1 "must then be read with that in
  mind". A weak optimiser gives values that are too high, not too low, so this does not affect
  the upper bounds. It means the true optimum may be further below LZ than we found.
* Arm 2's unit suite had 1 failure in 15: `test_newton_hull.test_independent_polyhedral_check`
  ("nan not less than inf"). The random test body there has an infinite exact value at
  delta = 0, so the tolerance became infinite. PREREG-LZ.md has no test gate. We report it.
  It concerns a test body, not the graded one.
* AMENDMENT-2.md's "Headline" sentence ("A record is claimed only if C1 (or S2/S4) and C0' and
  C3' (or S3'/S4') all pass") is written in terms of the arm-3/4 gates. We read it as covering
  arms 3 and 4, as its section and AMENDMENT-3.md's wording show. A stricter reader could
  apply it to every arm. We say so openly rather than hide it, and AMENDMENT-5.md adds a
  separate exact-rim certification of the arm-1 and arm-2 bodies.

### Arm 4: why S0' failed (diagnosis after reading; it changes no verdict)

The amendment-2 `test_straddle` suite ran 16 tests and 3 failed:

1. `test_tiling_and_validity`. The test's random generator draws delta up to 0.9 (1 - a tan d),
   so y = 1 - delta can fall below the code's validity floor Y_MIN = 0.2. `validity_float`
   correctly reported `y_ge_0.2: False`. This is a defect in the test generator. The graded
   body has y = 0.958.
2. `test_apex_range`. Over an apex interval of +-1e-6 the enclosure was 2.87e-5 wide, and the
   test demanded 1e-5. `interval_straddle` evaluates the closed form in naive interval
   arithmetic, so each of the roughly ten occurrences of a widens the result separately (the
   dependency effect). The width scales with the interval: at the graded +-1e-12 it predicts
   about 3e-11, and the observed gap between the graded upper bound and the 50-digit value,
   2.8e-11 for two junctions, matches. The 1e-5 limit was a guess. The bound is still valid,
   just loose.
3. `test_encloses_point_value`. `interval_straddle` writes `dJ_upper` with
   `mpmath.nstr(..., 25)`, which rounds to nearest. It should round up. The stored upper bound
   can therefore sit up to about 5e-30 below the true enclosure, and here it did, by 1.8e-30
   (slack allowed: 1e-30). This is a real, if tiny, lapse of rigour in how the bound is written
   out. It is 24 orders of magnitude below the claimed gain. AMENDMENT-5.md fixes it for future
   use.

### Arm 3: why C3' failed

`newton_hull` could not build the n = 4 chain body ("2 interior facets cross the rim"). It
samples the rim at most at 65,536 points, and a facet nearly tangent to the true circle near the
chain can pass between samples. On every chain where it ran (n = 1, 16, 64), newton_hull agreed
with the closed form within 8.9e-16. verify_poly agreed on n = 1, 4, 16 within 2.7e-15.
AMENDMENT-5.md pre-registers an exact-rim evaluator, which tests this diagnosis.

## Reproduction

All stored values reproduced on the second pass, to every stored digit: C1 (50-digit value
and enclosure), S2 (50-digit value and enclosure) and S4 (total upper bound).

## Scoop check (2026-11-28, about 17:05 UTC)

arXiv API, newest first, for Newton "minimal resistance": the newest relevant entries are
R. López's 2026 generalisations, Buttazzo's survey 2511.01041, LWZ 2009.12128 and LZ
1905.02028. None gives a body for the infinite-height problem below 2.140225047120. Two web
searches found the same. Wachsmuth 2511.09177 has no infinite-height values (free optimisation
only up to M = 1.5). Lokutsievskiy-Plakhov 2608.17783 is a 2D problem. **We found no published
body below LZ.**

## What is claimed

New best-known upper bounds for Newton's problem at infinite height, as explicit bodies
conv(disk U finite point set) with D_2 symmetry, evaluated by two independent methods:
J_inf <= 2.1398034524 (arm 2) and J_inf <= 2.1399375108 (arm 1). These are numerical
evaluations in double precision with two agreeing methods, not interval-certified bounds and
not a claim of optimality. AMENDMENT-5.md (arm 6) pre-registers a 60/90-digit exact-rim
re-evaluation.
