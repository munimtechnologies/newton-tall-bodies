# Grade: machine check of NOTE-ARM11-INRADIUS.md

MV2 of Munim, Inc., 2026-11-30. Text CC BY 4.0. Graded by AI agents working in MV2's name; no human has checked
this grade or the note.

## What ran

- Commit `6225a85d4d9a0e4b6e4d8e0015040b74eb4fc57c` (NOTE-ARM11-INRADIUS.md, check_inradius_note.py and
  test_inradius_note.py as committed in v0.7.8, unchanged since).
- On MV2's Dell desktop, Windows, Python 3.11, pure Python. One run, launched once.
- Raw outputs, copied unchanged: `results-inradius/unittest_inradius.txt`, `results-inradius/stdout.txt`,
  `results-inradius/inradius_results.json`, `results-inradius/COMMIT.txt`. stderr was empty.

## Tests

`python -m unittest -v test_inradius_note`: **Ran 5 tests, OK.** These test the chord bound with the inradius
(Lemma 1') on random polyhedral bodies, the flat-contact lemma (Lemma 3) on random polygons, the closed-form mean
equation of the most concentrated admissible distribution, and that the ceiling-path cost lies between the Hoelder
cost and the true cost of the ceiling body at every level.

## Prediction (written in the note before any run)

"The SUMMARY value of `check_inradius_note.py` lies in [1.65, 1.71]."

    SUMMARY ceiling_relaxed_total=1.672710 hoelder_total=1.570796 (pi/2=1.570796) hull_total=2.260874 (7pi^3/96=2.260874)

**1.672710 lies in [1.65, 1.71]. The prediction holds.** The two reference totals are exact: the Hoelder column
integrates to pi/2 and the true column to 7 pi^3/96, so the quadrature is sound. The value is stable under refinement
(1.672715, 1.672712, 1.672710 at N = 200, 400, 800).

## Hand table against the machine

| t | hand C_t | machine C_t | difference |
|---|---|---|---|
| 0.10 | 1.020 | 1.019647 | -0.0004 |
| 0.20 | 1.154 | 1.151355 | -0.0026 |
| 0.35 | 1.332 | 1.330016 | -0.0020 |
| 0.50 | 1.531 | 1.529163 | -0.0018 |
| 0.65 | 1.798 | 1.797122 | -0.0009 |
| 0.80 | 2.203 | 2.203398 | +0.0004 |
| 0.90 | about 2.596 | 2.600041 | +0.004 |
| total | about 1.68 | 1.672710 | -0.007 |

The three-node Simpson hand values were slightly high at middle heights, and the total was 0.007 high. Nothing in
the note's argument depends on these digits.

## What this does and does not establish

- **Established (machine-checked arithmetic on hand-proved lemmas):** on the pi/2 ceiling path, where the averaged
  conditions force rho(t) = 1 - t, the chord bound with the inradius plus the flat-contact lemma give a per-level
  cost that integrates to **1.6727**, against pi/2 = 1.5708 for Hoelder and 2.2609 for the true ceiling body. So the
  path that caps every (A, P, w) programme at pi/2 is no longer a cap once the inradius is tracked.
- **Not established:** a new floor. The value V' of a programme with the inradius in its state satisfies only
  1.417 <= V' <= 1.6727 on present knowledge. Another path may be cheaper. NOTE-ARM13-DESIGN.md explains what the
  programme needs and why it is harder than the earlier ones.
- The lemmas themselves are proved by hand only and tested on random bodies. No human has checked them.
