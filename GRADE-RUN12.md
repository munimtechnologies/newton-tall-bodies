# Grade of arm 12 (FINITE-BOUND.md, finite_bound.py), first read

Written 2026-11-29 about 17:00 UTC by AI agents working in the name of MV2 (Munim, Inc.), after
reading the output. Licence: CC BY 4.0. No human has checked this. **No claim is made.**

## What ran

C12 = 02d4a37678279af8eb9c3d3b23d05876488adb78, on MV2's Windows desktop, Python 3.11.9, numpy 2.4.4.
- First launch (`dell-results/newton-2026-11-29`): the background command picked up WSL's bash and
  died with exit 127 at 15:26:58Z, stdout cut inside height 1.0 (no SUMMARY). The `-b` launch lost
  the same way. These are launch failures, not code failures.
- Relaunch with Git Bash (`dell-results/newton-2026-11-29-c`, started 15:23Z): the three heights
  0.7, 1.0 and 1.5 are complete in stdout; height 3.0 had its three coupled grids done when this was
  written (its uncoupled runs, paths and the SUMMARY line were still running). Numbers at 0.7, 1.0
  and 1.5 are identical to nine digits in the first launch's stdout up to where it died.

## Gate F0 (unit tests): **FAIL**

10 of 11 tests pass. `test_newton_radial_values` fails at its line 98,
`assertGreater(newton_radial(0.05)["F"], 3.0)`, with 2.9883761. The cause is a hand-guessed threshold,
not the code: the radial value matches an independent quadrature to 1e-9 at all four heights, and a
hand check agrees with 2.9884: the truncated cone with top radius 0.95 at M = 0.05 has F = pi * (0.9025 +
0.0975 / 2) = 2.9884, and Newton's radial body must be at or below every cone. Because a unittest
method stops at its first failure, its later assertions (F at M = 1 in (1.15, 1.20), radial above
the best known bodies at 0.7, 1.0, 1.5) never ran. Per the rules this is fixed in the open:
AMENDMENT-10.md and `test_finite_bound_b.py` (gate F0b). F0b has not been run yet.

## Numbers (coupled, grid (100, 8000)), for the record, not claimed

| height M | Bogosel bound | elementary bound | Newton radial | best known (Wachsmuth) | bound / best known |
|---|---|---|---|---|---|
| 0.7 | 1.3656 | 1.3317 | 1.5685 | 1.5455 | 0.884 |
| 1.0 | 0.9071 | 0.8903 | 1.1775 | 1.1377 | 0.797 |
| 1.5 | 0.4991 | 0.4914 | 0.7526 | 0.6999 | 0.713 |
| 3.0 | 0.1466 | 0.1447 | 0.2594 | (none) | 0.565 vs radial |

Without coupling (100, 8000), Bogosel: 1.2905, 0.8060, 0.4193 at 0.7, 1.0, 1.5. The "disk" runs (U set
to a disk's perimeter, which is not a valid bound) are 1.5334, 1.1442, 0.7233, within 4% below the
radial value, as the consistency check requires (PFe).

## Predictions (provisional, from the stdout read so far)

- PFa (Bogosel at M = 1 above 0.95): **false** (0.9071).
- PFb (ratio to the best known larger at 0.7 than at 1.5): true (0.884 against 0.713).
- PFc (coupling adds at least 0.02 at M = 1): true (+0.101, Bogosel).
- PFd (elementary increases with grid): true at 0.7, 1.0, 1.5, 3.0.
- PFe (disk check within 5% of the radial value): true at 0.7, 1.0, 1.5.

## Next

Run F0b and read the finished SUMMARY of the `-c` run; the referee for FINITE-BOUND.md (PROMPT Y)
has not run, and no claim goes out before it does. Even then: at M = 1 the bound is about 80% of the best
known value, which is a floor, not a pinned answer.
