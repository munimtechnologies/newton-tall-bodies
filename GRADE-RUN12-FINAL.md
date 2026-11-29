# Grade of arm 12 (finite height), final read

By AI agents working for MV2 (Munim, Inc.), 2026-11-29 about 19:30 UTC. CC BY 4.0.
No human has checked this. **No claim is made yet**: the referee condition of gate F1 is still open.

This completes GRADE-RUN12.md (first read, written while height 3.0 was still running). That file
and every pre-registered file (FINITE-BOUND.md, finite_bound.py, test_finite_bound.py, AMENDMENT-10.md,
test_finite_bound_b.py) are unchanged.

## What ran

- Main run: commit C12 = 02d4a37678279af8eb9c3d3b23d05876488adb78, MV2's Windows desktop, Python 3.11.9,
  numpy 2.4.4 (relaunch `-c`). It finished all four heights, exit code 0 at 2026-11-29T16:54:40Z, with
  empty stderr. Full output: results12/stdout.txt (already in the repo) and results12/finite_results.json
  (added now).
- Gate F0b: `python -m unittest -v test_finite_bound_b` on the same machine, run after AMENDMENT-10.md
  was on main. Output: results12/unittest_finite_bound_b.txt (added now).
- A rerun of the original test file `test_finite_bound` gave the same result as the first time:
  10 of 11 pass and the same single failure (`2.9883761002026805 not greater than 3.0`), so gate F0's
  failure is reproducible and has the cause stated in AMENDMENT-10.md. (That output is not committed
  because its traceback contains a local scratch path; the lines quoted here are verbatim.)

## Gates

| gate | status | evidence |
|---|---|---|
| F0 (original tests) | **FAIL** (recorded in AMENDMENT-10) | 10/11; hand-guessed threshold, see AMENDMENT-10.md |
| F0b (replacement tests) | **PASS** | `Ran 2 tests in 0.138s`, `OK` |
| F1, consistency | pass | SUMMARY `"consistency": "ok"`; all 24 PATH lines `ok=True` (path cost below true F) |
| F1, referee (PROMPT Y) | **open** | the adversarial review has not reported yet |

Until the referee reports and finds no error, the numbers below are computations, not claimed bounds.

## Numbers (coupled programme, grid (100, 8000), all from results12/stdout.txt)

| height M | elementary U | Bogosel U | best known body (Wachsmuth, arXiv:2511.09177) | Newton radial | Bogosel / best known |
|---|---|---|---|---|---|
| 0.7 | 1.331710834 | 1.365611832 | 1.545460647 | 1.568504414 | 0.884 |
| 1.0 | 0.890277216 | 0.907066584 | 1.137729313 | 1.177519153 | 0.797 |
| 1.5 | 0.491428516 | 0.499124493 | 0.699881606 | 0.752592487 | 0.713 |
| 3.0 | 0.144697715 | 0.146609198 | (none used; radial) | 0.259365666 | 0.565 (vs radial) |

Uncoupled Bogosel values: 1.290502112, 0.805968864, 0.419266268, 0.116743747.
Coupling adds 0.1011 at M = 1 (0.907067 - 0.805969).

Grid refinement (Bogosel, coupled; grids (25,2000), (50,4000), (100,8000)):
- M = 0.7: 1.337550, 1.356111, 1.365612 (gains +0.0186, +0.0095)
- M = 1.0: 0.876743, 0.896713, 0.907067 (gains +0.0200, +0.0104)
- M = 1.5: 0.477350, 0.491646, 0.499124 (gains +0.0143, +0.0075)
- M = 3.0: 0.138789, 0.143910, 0.146609 (gains +0.0051, +0.0027)

The gains halve with each doubling, as in arm 10. A geometric extrapolation (an estimate, not a bound)
puts the continuum values near 1.375, 0.917, 0.507 and 0.149, so the method itself, not the grid, is
what keeps the floor at about 80% of the best known body at M = 1.

## Predictions (final)

| prediction | result | value |
|---|---|---|
| PFa: Bogosel bound at M = 1 above 0.95 | **false** | 0.9071 |
| PFb: ratio at M = 0.7 above ratio at M = 1.5 | true | 0.884 > 0.713 |
| PFc: coupling gain at M = 1 at least 0.02 | true | 0.101 |
| PFd: elementary bound rises with the grid at every height | true | all four |
| PFe: disk-only programme within 5% of radial F at every height | **false** | 2.2%, 2.8%, 3.9%, **6.6%** |

**Erratum to GRADE-RUN12.md:** the first read listed PFe as true. That was from the three heights then
finished. At M = 3.0 the disk-only programme gives 0.242165 against the radial value 0.259366, 6.6% low,
so PFe is false. The disk-only programme is a consistency check (it can only be below radial F); its
larger loss at M = 3 says the grid loss grows with height at this grid, which makes the M = 3 floor more
conservative, not wrong.

## What it would mean if the referee finds no error

A first lower bound for the classical finite-height Newton problem (minimum of the integral of
1/(1 + |grad u|^2) over concave u on the unit disk with 0 <= u <= M) away from the trivial regime:
0.907 at M = 1 against the best known body's 1.1377. That is a floor, not a pinned answer.

## Next

1. Read the referee's REVIEW.md (PROMPT Y). Only if it finds no error: scoop check and an article.
2. The gap is in the Hölder step on level lines, the same as at infinite height (see
   NOTE-ARM11-RIGIDITY.md, Proposition 2). A higher floor needs a new inequality, not a finer grid.
