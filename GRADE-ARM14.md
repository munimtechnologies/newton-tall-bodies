# Grade: arm 14, where the gap between the floor 1.459 and the record body 2.1398 lives

MV2 of Munim, Inc., graded 2026-12-07 by AI agents working in MV2's name against PREREG-ARM14.md, which was
published before the run. **No human expert has checked it.** Text CC BY 4.0. Output: `results14/`.

## The run

Compete job `newton-arm14-v1`, one CPU, 2026-12-06 00:16 to 00:19 UTC, commit
b6602701269a9ef8717cd1db595780008f77b313 (`results14/COMMIT.txt`). The same plan was also queued on MV2's Linux
machine; that copy never started, so this is the only run.

## Gates: all passed

K0 `test_gap_anatomy`: 11 tests, OK. G1: J = 2.139805552 against the certified 2.139803452 (2.1e-6). G2 to G7: pass
(`results14/stdout.txt`). Controls: cone J = 3.141592808, J/H = 1.000000000000; offset apex J = 3.895575081 (exact
3.895574890), lemma term 0.502654849 (exact 0.502654825). Coarse and fine grids agree to 1.0e-5 in J.

## Result (fine grid, 32,768 normals, 8,000 levels)

| Quantity | Value |
|---|---|
| J, the body's cost | 2.139805552 |
| H = int w^3 / P^2, Hoelder with the true perimeter | 1.776648600 |
| C, with the perimeter bounds (Bogosel, elementary and coupling-only all equal) | 1.768115568 |
| floor | 1.459 |
| lemma term int 2 m V | 0.243440718 |

| Loss | Size | Share of the gap 0.6808 |
|---|---|---|
| Hoelder (speed not constant along a level line) | 0.3632 | **53.3 %** |
| perimeter bound | 0.0085 | 1.3 % |
| path (the body's area path is not the cheapest) | 0.3091 | 45.4 % |

Lead = **hoelder**. Lemma capture 0.670 >= 0.5, so by the rule the lemma term is worth chasing.

Three things the table shows:

* The perimeter bounds are not the problem. On the record body the coupling P <= t w + 2A is nearly an equality at
  every height (P / (t w + 2A) is at least 0.99 in each of the 100 height bins), and Bogosel's bound never binds.
* The record body's own Hoelder cost is 1.777, far above the floor. The programme's cheapest path is a different
  body, not a sharper version of this one. NOTE-ARM17-RIDGE.md identifies it (the full-diameter ridge, Hoelder
  cost about 1.483 by hand) and concludes that the 45 % "path" share cannot be won back by path constraints.
* The elementary lemma F_t >= H_t + 2 m V_t already sees two thirds of the Hoelder loss on this body. H + lemma is
  2.020.

## Predictions: 7 of 7 held

| | Prediction | Outcome |
|---|---|---|
| A1 (75 %) | every gate passes | held |
| A2 | lead hoelder 45 %, path 35 %, perimeter 20 % | hoelder |
| A3 (70 %) | C on the record path in [1.5, 1.9] | held (1.768) |
| A4 (60 %) | Hoelder share >= 0.25 | held (0.533) |
| A5 (65 %) | lemma capture >= 0.5 | held (0.670) |
| A6 (80 %) | J - H > 0.1 | held (0.363) |
| A7 (70 %) | C elementary within 0.02 of C Bogosel | held (equal) |

## Limits

A measurement on one body, not a bound. Nothing here changes the proved floor.
