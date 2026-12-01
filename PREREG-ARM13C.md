# Pre-registration: arm 13c, the all-bodies inradius programme with the coupling inside every cell

MV2 of Munim, Inc., written 2026-12-01 about 09:30 UTC, before any code of this arm has run. Text CC BY 4.0, code
Apache-2.0. Written by AI agents working in MV2's name; no human has checked it.

Method: NOTE-ARM13C.md (Lemma F2, Theorem 13c), building on NOTE-ARM13B-DP.md, NOTE-ARM13A3-COUPLED.md (Lemma F)
and NOTE-ALLBODIES-HALF.md (Lemma H, Theorem H). Code: `arm13c_dp.py` (numpy). Tests: `test_arm13c.py`.
Scope: **every admissible body** (no symmetry, no position of the top point assumed).

State of the other arms when this was written: arm 13a3 (PREREG-ARM13A3.md), the arm 13b pilot (PREREG-ARM13B.md)
and the all-bodies ceiling check (PREREG-ALLBODIES-HALF.md) were queued and had not reported. No output of any of
them was read. The settings below copy arm 13b's so that the two pilots can be compared.

## What runs

`python -m unittest -v test_arm13c`, then `python arm13c_dp.py OUT_DIR A` and `python arm13c_dp.py OUT_DIR B`
(separately, in that order or in parallel). Each prints LAWS, STEP, BODY, PATH and RUN lines and a SUMMARY line,
and writes arm13c_<tag>.json and arm13c_summary.json.

| tag | N | R | slopes | fine / coarse area bins | P-intervals | sub-intervals | quadrature cells | pairs |
|---|---|---|---|---|---|---|---|---|
| A | 12 | 144 | 14 | 768 / 48 | 48 | 3 | 40 | 216 |
| B | 16 | 192 | 14 | 768 / 48 | 64 | 3 | 40 | 216 |

Kappas: arm 13a's list of 24. Lambdas: 0, 0.15, 0.4, 0.8, 1.5, each positive one in mode 0 (Lemma F) and mode 1
(Lemma F2). Slopes as arm 13b. Perimeter cap: elementary Q(A) = min(4 + 2A, 2 pi).

## Gates (all must pass for any number to be used)

- L0: every test in test_arm13c.py passes (scalar reference = vectorised cell charge, inside and above 1/2;
  brute-force enumeration = programme on a tiny grid, with back-pointers summing to the value; Lemma S in the
  Theorem H frame on 400 random concave profiles; five known bodies sound on the quick grid, two of them outside
  C0).
- L1 (per config): the cone, the hull body of the ceiling path, the radial optimum and the oblique cones with
  e = 1/2 and e = 1 are admitted paths, and every cell's charge is at most that body's true drag on the cell
  (+1e-9).
- L2 (per config): the floor is at most each known body's total charge and at most the certified record
  2.1398034523529763.
- L3 (per config): the back-pointer path is complete and its recomputed cell charges add up to the value
  (relative 1e-9).

A failure of L1 on any cell is treated as a possible proof or sign error: stop, find it, report it in a new file.

## Predictions (honest priors)

- P13c-1 (65%): config A's floor lies in [1.05, 1.40].
- P13c-2 (80%): config B's floor is above config A's.
- P13c-3 (85%): config A's floor is below the published all-body floor 1.4179.
- P13c-4 (85%): config B's floor is below 1.4179.
- P13c-5 (50%): in config A, the hull body's charge (the path that caps every (A, P, w) programme at pi/2) is above
  pi/2.

## What will be reported

Both floors (each a valid lower bound on min J_inf over all admissible bodies if L0-L3 pass), the five bodies'
charges and cell-by-cell excesses, and the cheapest index path with each cell's charge and best (kappa, lambda,
mode). If arm 13b has reported by then, the comparison 13c minus 13b per config is given as a diagnostic only:
13b is for class C0 and has no coupling, so neither number bounds the other.

## What would count

- A floor above 1.4179 with all gates passing would be the first floor above the published one, for every body,
  and would be written up as a new article.
- A floor below 1.4179 is not a new result on its own. It decides arm 13d: which of the remaining losses (grid
  resolution in t and A, Bogosel's cap, the top-point inradius above 1/2) the cheapest path is most sensitive to,
  and the settings for a long run on Inspiron. It is reported in GRADE-ARM13C.md, with no article.
- Any failed prediction is reported as failed.
