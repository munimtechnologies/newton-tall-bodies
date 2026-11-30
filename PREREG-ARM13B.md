# Pre-registration: arm 13b pilot, the three-dimensional inradius programme

MV2 of Munim, Inc., written 2026-11-30 about 20:30 UTC, before any code of this arm has run. Text CC BY 4.0, code
Apache-2.0. Written by AI agents working in MV2's name; no human has checked it.

Method: NOTE-ARM13B-DP.md (Lemma S, P, Q, Theorem 13b). Code: `arm13b_dp.py` (numpy). Tests: `test_arm13b.py`.
Scope: class C0 (bodies with u(0) = 1; ERRATUM-INRADIUS-SCOPE.md). When this file was written, arm 13a3
(PREREG-ARM13A3.md) had not been run either; nothing of its output was read.

## What runs

`python -m unittest -v test_arm13b` and then `python arm13b_dp.py OUT_DIR`, which runs two configurations in
this order and prints STEP, LAWS, BODY and RUN lines and one SUMMARY line:

| tag | N | R | slopes | fine / coarse area bins | P-intervals | sub-intervals | quadrature cells |
|---|---|---|---|---|---|---|---|
| A | 12 | 144 | 14 | 768 / 48 | 48 | 3 | 40 |
| B | 16 | 192 | 14 | 768 / 48 | 64 | 3 | 40 |

Kappas: arm 13a's list of 24. Slopes SIG = 0, 0.25, 0.5, 0.7, 0.85, 1, 1.15, 1.3, 1.5, 1.75, 2, 2.5, 3, 4.
Perimeter cap: elementary Q(A) = min(4 + 2A, 2 pi). No coupling multiplier (lambda = 0).

## Gates (all must pass for any number to be used)

- K0: every test in test_arm13b.py passes (scalar reference = vectorised cell charge; brute-force enumeration =
  programme on a tiny grid; Lemma S on 300 random concave profiles; known bodies sound on the quick grid).
- K1 (per config): the cone, the hull of the disk with a centred segment (the ceiling path) and the radial optimum
  are admitted paths, and every cell's charge is at most that body's true drag on the cell (+1e-9).
- K2 (per config): the floor is at most each of those three bodies' total charge and at most the certified record
  2.1398034523529763.

A failure of K1 on any cell is treated as a possible proof or sign error: stop, find it, report it in a new file.

## Predictions (honest priors)

- P13b-1 (60%): config A's floor lies in [1.00, 1.40].
- P13b-2 (75%): config B's floor is above config A's.
- P13b-3 (90%): config A's floor is below the published all-body floor 1.4179.
- P13b-4 (90%): config B's floor is below pi/2.

## What will be reported

Both floors (each a valid lower bound on min J_inf over C0 if K0-K2 pass), the three bodies' charges, and the
programme's own hardest path (A, rho and slope bins per node, each cell's charge and kappa), for diagnosis only.

## What would count

- A floor above 1.4179 with all gates passing would be the first floor above the published one, for class C0
  only, and would be written up with that restriction in the first sentence.
- A floor below 1.4179 is not a new result on its own. It is a pilot: it shows whether the slope state and the
  separable charge work end to end and which path is hardest. That decides arm 13c (Bogosel's cap, Lemma F if
  arm 13a3 supports it, finer grids on Inspiron) and is reported in GRADE-ARM13B.md, with no article.
- Any failed prediction is reported as failed.
