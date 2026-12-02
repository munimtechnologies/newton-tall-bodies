# Grade: gate F0c of arm 12, the finite-height floor (AMENDMENT-11.md)

MV2 of Munim, Inc., graded 2026-12-02 about 22:40 UTC. Text CC BY 4.0. Graded by AI agents working in MV2's
name against AMENDMENT-11.md, committed before the run. **No human has checked this grade.**

## The run

* Plan `finite-random` of `run_from_repo.py`, run on Inspiron by `inspiron/run_queue_1202.sh` at commit
  `e1d200982a46531d6d925cabdb7a0c9c96958e92`. Python 3.14.4, numpy 2.5.5. Started 2026-12-02 18:22:43 UTC,
  ended 18:31:30 UTC, exit 0.
* Outputs, unchanged: `results12/f0c/unittest_finite_random.txt`, `unittest_finite_bound_b.txt`,
  `runner-stdout.txt`, `COMMIT.txt`, `sha256.txt`, `runner_exit_codes.json`.

## Gate

| gate | result | evidence |
| --- | --- | --- |
| F0c | **pass** | `test_finite_bound_random`: Ran 6 tests in 518.9 s, OK. All 6 tests ran and none was skipped |
| F0b (repeated) | **pass** | `test_finite_bound_b`: Ran 2 tests, OK |

What the six tests saw (key lines, verbatim numbers):

* Geometry: Monte Carlo worst |F - F_mc| = 0.00277 and |A - A_mc| = 0.00308. The limit was 0.012.
* Perimeter facts: 540 heights were used and 0 skipped. The minimum elementary slack and minimum Bogosel slack
  were both 6.28e-12, at pyramid-0. The minimum coupling slack was -2.6e-10 (polygonal cone: -1.0e-10). These
  are rounding-level values on bodies where the coupling inequality P <= t w + 2A holds with equality (hulls of
  the disk and a point or segment). The test's tolerance allows this, and the test passed.
* Paths: the smallest margin of a body's path charge below its exact F was 0.173065 on the (20, 800) grid and
  0.054515 on the (100, 8000) production grid, both at polycone-48 with the Bogosel bound.
* Programme: at M = 1 the bound was 0.847612 and the lowest of 21 test bodies had F = 1.454642. At M = 3 the
  bound was 0.133007 and the lowest of 27 bodies had F = 1.119780.

## Claim (rule of AMENDMENT-11)

F0c passed, so the finest-grid Bogosel floors of arm 12 can be claimed: for the classical finite-height problem
(minimise int_D 1/(1 + |grad u|^2) over concave u on the unit disk with 0 <= u <= M),

| M | proved floor (assuming Bogosel's Theorem 6) | best known body (Wachsmuth, arXiv:2511.09177) |
| --- | --- | --- |
| 0.7 | 1.3656 | 1.5455 |
| 1 | 0.9070 | 1.1377 |
| 1.5 | 0.4991 | 0.6999 |
| 3 | 0.1466 | - |

The write-up must also state three things openly: the original gate F0 failed, gate F0b was added after the
fact, and the floors rely on Bogosel's Theorem 6 (AMENDMENT-11). The article is planned for a following run
(one result per article, at most two articles per field per day).

## Predictions (exploratory)

| prediction | result |
| --- | --- |
| all 6 tests pass (90%) | **held** |
| smallest production-grid margin >= 0.02 (75%) | **held** (0.054515) |
| the cone's coupling slack below 1e-6 (95%) | **held** (polygonal cone: magnitude 1.0e-10) |
| smallest Bogosel slack on a ridge body (70%) | **failed** (it was at pyramid-0) |

## Limits

One run on one machine. The test bodies are piecewise linear, so they are not the optimal bodies. The floors are
evaluated in floating point with the margins written in FINITE-BOUND.md and are not interval arithmetic. Made
with AI agents working in MV2's name.
