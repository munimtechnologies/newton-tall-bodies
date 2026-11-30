# Pre-registration, arm 13a2: where the per-cell inradius charge loses on the ceiling path

MV2 of Munim, Inc., committed 2026-11-30 before any code below has run. Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; no human has checked it. Code: arm13a2_diag.py, test_arm13a2.py
(they use lemma_b.py and arm13a_paths.py from v0.8.0 unchanged). Context: GRADE-ARM13A.md.

## Why this run

Arm 13a's sound cell charge of the pi/2-ceiling path (A = pi (1 - t), rho = 1 - t) was 1.5562 at N = 40 (main),
1.5816 at N = 40 (fine) and 1.5893 at N = 80 (main), against a per-level value of 1.6727 with the true perimeter.
The three-dimensional programme (arm 13b) has to choose its kappa list, brackets and grid. This run measures the
separate loss of each ingredient on that one path, so 13b's settings come from measurements.

## What runs

1. `python -m unittest -v test_arm13a2` (pure Python).
2. `python arm13a2_diag.py arm13a2_results.json`, ceiling path only:

| Run | N | Brackets (nP, n_sub, nq) | kappas | perimeter | sound charge? |
|---|---|---|---|---|---|
| R0 | 40 | 32, 4, 160 | arm 13a (24) | free | yes (should equal arm 13a's 1.556163767) |
| R1 | 40 | 32, 4, 160 | dense (24 + 0.05..3.00) | free | yes |
| R2 | 40 | 32, 4, 160 | arm 13a | known: [pi(2 - t1), pi(2 - t0)] | no, diagnostic |
| R3 | 40 | 64, 16, 320 | arm 13a | free | yes |
| R4 | 40 | 64, 16, 320 | dense | known | no, diagnostic |
| R6 | 160 | 32, 4, 160 | arm 13a | free | yes |
| R5 | 80 | 64, 16, 320 | dense | free | yes |

It also prints the lower Riemann sum of the per-level bound (true P) at N = 40, 80 and 160, as a reference only.

## Gates (a failure is a bug and blocks any reading)

- **H0** All unit tests pass.
- **H1** R0 reproduces arm 13a's ceiling N = 40 main total 1.5561637670706268 within 1e-9.
- **H2** Every sound run (R0, R1, R3, R5, R6) has every cell finite and at most its true cost on the hull body plus
  1e-9.
- **H3** R1 >= R0 (superset of kappas) and R3 >= R0 - 1e-9 (nested brackets).

## Predictions (graded on the SUMMARY line; honest probabilities)

- **P13a2-1** Kappa gain R1 - R0 >= 0.005. *50%.*
- **P13a2-2** Known-perimeter gain R2 - R0 >= 0.02. *55%.*
- **P13a2-3** R5 (N = 80, fine16, dense, free P) > 1.60. *65%.*
- **P13a2-4** R6 (N = 160, main) > pi/2. *90%.*

## What each outcome means (written now)

- A large kappa gain means 13b needs a dense or adaptive kappa list per cell (e.g. a golden-section search per
  cell, which is still sound because every kappa gives a valid bound).
- A large known-perimeter gain means the free perimeter is the main structural loss. Then the next idea is a
  perimeter variable in the state, or a sharper perimeter range from the coupling inequality P <= t w + 2A of
  COUPLED-BOUND.md. That inequality is not yet used inside cell_bound.
- R4 against the lower Riemann sum at N = 40 shows what is left after all three fixes: the convexification in w and
  the remaining grid loss.

## Not claimed

No floor. These are evaluations of one fixed path. Runs R2 and R4 are not bounds for any programme.
