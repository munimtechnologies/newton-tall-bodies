# Grade, arm 13a2: where the per-cell inradius charge loses on the ceiling path

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0. Graded by AI agents working in MV2's name; no human has checked
it. Pre-registration: PREREG-ARM13A2.md (committed in 6e45d15f before any of its code ran). Raw output:
results-arm13a2/ (stdout.txt, unittest_arm13a2.txt, arm13a2_results.json, COMMIT.txt, exit.txt). Run on the Dell
(Windows, Python 3.11) from commit 6e45d15f4ecfe7e4bb97ff58b81176432b39b1f8, about 09:06 to 10:49 UTC on
2026-11-30 (103 minutes, sharing the CPU with other jobs). Exit code 0, stderr empty.

## Gates (all pass)

| Gate | Result |
|---|---|
| H0 unit tests | **pass**: `Ran 5 tests in 0.804s`, `OK` |
| H1 R0 reproduces arm 13a (1.5561637670706268) | **pass** (R0 = 1.5561637670706268) |
| H2 sound runs finite and <= truth | **pass** (largest excess over the hull body's true cell cost: -7.109e-03 R0/R1, -6.277e-03 R3, -1.827e-03 R5, -7.129e-04 R6) |
| H3 supersets not lower | **pass** (R1 >= R0, R3 >= R0) |

No best kappa sat at an end of its list in any run.

## Numbers (copied from SUMMARY)

| Run | N | Brackets | kappas | Perimeter | Total | Gain over R0 |
|---|---|---|---|---|---|---|
| R0 | 40 | main | arm 13a | free (sound) | 1.556163767 | 0 |
| R1 | 40 | main | dense | free (sound) | 1.564941167 | +0.008777 |
| R2 | 40 | main | arm 13a | known (diagnostic) | 1.623400844 | **+0.067237** |
| R3 | 40 | fine16 | arm 13a | free (sound) | 1.587149785 | +0.030986 |
| R4 | 40 | fine16 | dense | known (diagnostic) | 1.640483101 | +0.084319 |
| R6 | 160 | main | arm 13a | free (sound) | **1.606295334** | |
| R5 | 80 | fine16 | dense | free (sound) | **1.625915868** | |

Reference (lower Riemann sum of the per-level bound with the true perimeter, not a bound used anywhere): N = 40
1.643116607, N = 80 1.657903967, N = 160 1.665310754. pi/2 = 1.570796327.

## Predictions (all four held)

- **P13a2-1** kappa gain R1 - R0 >= 0.005: **held** (0.008777).
- **P13a2-2** known-perimeter gain R2 - R0 >= 0.02: **held** (0.067237).
- **P13a2-3** R5 > 1.60: **held** (1.625916).
- **P13a2-4** R6 > pi/2: **held** (1.606295).

## What it shows

1. **The free perimeter is the main structural loss.** Knowing the perimeter adds 0.0672 at N = 40, more than
   twice the bracket gain (0.0310) and about eight times the kappa gain (0.0088). The three gains overlap: all
   three together (R4) add 0.0843, not their sum.
2. **Little else is left.** With all three fixed (R4 = 1.640483) the charge sits 0.002634 under the lower Riemann
   reference at N = 40. So the convexification in w, which a programme cannot avoid, costs very little on this
   path. What a programme must recover is the perimeter.
3. **Sound charges of the old ceiling path now clear pi/2 by a margin.** Three runs that a grid programme could
   actually make (free perimeter) exceed pi/2: R3 1.5871 (N = 40), R6 1.6063 (N = 160) and R5 1.6259 (N = 80, fine
   brackets, dense kappas), 0.055 above pi/2. Main-settings gains per doubling of N were 0.0331 (40 to 80, arm 13a)
   and 0.0170 (80 to 160), close to first order in 1/N.
4. **This is still one path.** It is the path that capped the old coupled programme, not the minimum over all
   paths. No floor is claimed. Whether some other index path is cheaper under this charge is what arm 13b answers.

## Next

Arm 13a3 (PREREG-ARM13A3.md, NOTE-ARM13A3-COUPLED.md) puts the coupling inequality P <= t w + 2A into the sound
charge with a multiplier. The inequality is exact on this path, so it aims at exactly the 0.067 loss measured
here. If it recovers most of it, arm 13b uses it, with dense kappas and brackets set between main and fine16.
