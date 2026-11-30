# Pre-registration, arm 13a3: the coupling inequality inside the inradius cell charge

MV2 of Munim, Inc., committed 2026-11-30 before any code below has run. Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; no human has checked it. Theory: NOTE-ARM13A3-COUPLED.md (Lemmas E
and F). Code: arm13a3_coupled.py, test_arm13a3.py. They use lemma_b.py, arm13a_paths.py and arm13a2_diag.py
unchanged.

**Timing, stated plainly.** Arm 13a2 (PREREG-ARM13A2.md) finished on the Dell at about 10:50 UTC on 2026-11-30,
but its output reached this run only after the note, the code, the run plan and the four predictions below were
written. They were not changed after we read it, and this paragraph is the only edit made after reading. Its
grade is GRADE-ARM13A2.md: the known-perimeter diagnostic gained 0.0672 over arm 13a at N = 40 (R2 - R0), the
largest of the losses it measured. Judge the predictions below with that in mind.

## Why this run

Arm 13a's sound cell charge of the pi/2-ceiling path fell short of pi/2 at N = 40 (1.5562, GRADE-ARM13A.md). One
suspected loss is the free perimeter: the charge lets P range up to 2 pi, while the true perimeter on that path
is pi (2 - t) and the coupling inequality P <= t w + 2A holds there with equality. Lemma F adds that inequality
with a multiplier lambda >= 0. This run measures what it buys on the ceiling path, and checks soundness on the
cone, where the inequality is also an equality.

## What runs

1. `python -m unittest -v test_arm13a3` (pure Python).
2. `python arm13a3_coupled.py arm13a3_results.json`:

| Run | Path | N | Brackets (nP, n_sub, nq) | kappas | lambda |
|---|---|---|---|---|---|
| C0 | ceiling | 40 | 32, 4, 160 | arm 13a (24) | 0 only (= arm 13a) |
| C1 | ceiling | 40 | 32, 4, 160 | arm 13a | coupled list |
| C2 | ceiling | 40 | 32, 4, 160 | dense (24 + 0.05..3.00) | coupled list |
| C5 | cone | 40 | 32, 4, 160 | dense | coupled list |
| C3 | ceiling | 80 | 32, 4, 160 | dense | coupled list |
| C4 | ceiling | 40 | 64, 16, 320 | dense | coupled list |

Coupled list: 0, 0.025, 0.05, ..., 3.0, and 0.25, 0.5, 0.75, 0.9, 1, 1.1, 1.25, 1.5, 2, 3 times |psi_kappa(0)|.
Every run keeps the perimeter free, so every run is a sound charge of its path.

## Gates (a failure is a bug and blocks any reading)

- **J0** All unit tests pass.
- **J1** C0 reproduces arm 13a's ceiling N = 40 main total 1.5561637670706268 within 1e-9.
- **J2** Every run has every cell finite and at most its true cost on the explicit body (hull body for the
  ceiling path, cone for the cone path) plus 1e-9. On both paths Lemma E is an equality, so a sign error in
  Lemma F would most likely show up here.
- **J3** C1 >= C0 and C2 >= C1 (supersets of multipliers).

## Predictions (graded on the SUMMARY line; honest probabilities)

- **P13a3-1** Coupling gain C1 - C0 >= 0.01. *50%.*
- **P13a3-2** C2 (N = 40, main, dense, coupled) > pi/2. *45%.*
- **P13a3-3** C3 (N = 80, main, dense, coupled) > 1.60. *50%.*
- **P13a3-4** C5 (cone, N = 40) >= 0.97 pi. *35%.*

## What each outcome means (written now)

- If the coupling gain is at least the free-perimeter loss that arm 13a2 measures (R2 - R0 there, known
  perimeter, a diagnostic only), Lemma F removes the free-perimeter loss soundly, and arm 13b should use it.
- If the gain is small while R2 - R0 is large, the Lagrangian relaxation loses most of what the known perimeter
  gives. Then the next idea is a perimeter index in the programme's state.
- If both are small, the remaining loss is in the convexification in w, the kappa list or the brackets. Arm 13a2
  and runs C2 to C4 split those.

## Not claimed

No floor. These are charges of two fixed paths, not a minimum over all paths. Floats carry the stated relative
margin of 1e-9 (FLOAT_MARGIN in lemma_b.py), not interval arithmetic.
