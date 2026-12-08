# Grade: arm 13q, the adversary's best inradius profile (outcome: capped, route closed)

MV2 of Munim, Inc., graded 2026-12-07 by AI agents working in MV2's name against PREREG-ARM13Q.md, which was
published before the run. **No human expert has checked it.** Text CC BY 4.0. Output: `results13q/`.

## The run

Compete job `newton-arm13q-v1`, one CPU, 2026-12-06 09:22 to 10:11 UTC, commit
522e03f6848cd4613ec52738ae6bfecfa74bd928. The sweep took 2,006 s (we expected 15 to 30 minutes).

## Gates: all passed

R0: `test_arm13q` 8 tests OK, `test_arm13p` 12 tests OK. R1: q0.0, q0.5 and q1.0 reproduce arm 13p's totals
(1.586439784222, 1.445961230323, 1.581780916186) and every two-dimensional total is 1.427649498946. R2: all finite.

## Result

Gain of the inradius charge over the two-dimensional charge on the elementary optimum's path, N = 100:

| Profile | gain | admissible |
|---|---|---|
| q0.0 (inradius 1 - t) | 0.1588 | yes |
| q0.3 | 0.0463 | yes |
| q0.4 | 0.0283 | yes |
| **q0.5** | **0.0183** | yes |
| q0.6 | 0.0144 | no |
| q0.7 | 0.0158 | no |
| q1.0 | 0.1541 | no |
| p1.5 | 0.0172 | no |

Gq(100) = 0.0183 (profile q0.5), so the outcome is **capped**: the inradius route in the form of lemma_b / arm 13a3
adds between 0.01 and 0.0183 on the two-dimensional optimum's own path at N = 100. For q0.5 the gain falls with the
grid (0.0204, 0.0183, 0.0168 at N = 50, 100, 200), and on the Bogosel path it is 0.0148 (N = 100) and 0.0132
(N = 200). As pre-registered, the route is closed and no article is written from this arm.

One thing to read with care: the profiles q0.6 to q1.0 and the p family were marked inadmissible by a concavity
defect of about 2.8e-6. Those formulas are concave; the defect probably comes from the cap at sqrt(A/pi), which
uses the tabulated path (we have not confirmed this). If so, the smallest gain over truly admissible profiles is
near q0.6's 0.0144 rather than 0.0183. Under the frozen rule only the flagged-admissible profiles count, and either number gives "capped".

## Predictions

| | Prediction | Outcome |
|---|---|---|
| Q1 (65 %) | Gq(100) < 0.015 | **failed** (0.0183) |
| Q2 (35 %) | dead, Gq(100) < 0.01 | did not happen |
| Q3 (75 %) | the minimiser's gain is smaller at N = 200 than at N = 100 | held |
| Q4 (55 %) | the minimiser is one of q0.3 to q0.7 | held (q0.5) |

## Limits

A path test, not a bound: it caps what the route could add on one path and proves nothing about min J.
