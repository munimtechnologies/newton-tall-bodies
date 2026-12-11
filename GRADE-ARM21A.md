# Grade: arm 21a, how low can the water-filling charge go?

MV2 of Munim, Inc. Graded 2026-12-11. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM21A.md (2026-12-09). Reasoning: NOTE-ARM21-CEILING.md.

Run: compete job `newton-arm21a-v1`, 2026-12-09 15:36-17:17 UTC (queue and setup included), python 3.12, numpy
2.1.3, scipy 1.14.1, 1 CPU; the programme took 469 s. fetch21a.py downloaded zonoid20.py from tag v0.9.19
(31506 bytes, sha256 6538a3df8a97107f54c55f4b69d708fc982952ece364b7b681dc84bd9144c22b). First run; nothing was
changed. Output: `results21a/` (stdout.txt, unittest_arm21a.txt, arm21a_results.json).

## Outcome: "in between" (all gates pass)

The smallest value of int W found over zonoid-schedule bodies is **1.8456** (M = 4, N = 40). By the reasoning of
NOTE-ARM21, no lower bound for Newton's infinite-height problem that is proved by bounding the water-filling
charge from below can exceed about 1.846. That is above the proved floor 1.459 and the Hoelder ceiling 1.4830,
and below the 2.05 the pre-registration needed for "W has room". The rule for this outcome: report the cap; no
programme decision.

| gate | result |
|---|---|
| T0 fetch and unit tests (6) | pass |
| G1 int W = int F = J on segment hulls in four families, and on a radial body | pass |
| G2 H <= W, SC <= W, W <= F, g <= v, water-filling identity, sum F = zonoid20's J, on 27 bodies | pass (worst violation 8.7e-14) |
| G3 gradient of int W vs central differences | pass (worst 1.8e-9) |
| G4 discretisation of the minimiser | pass: 4x angular nodes 1.845593786; 2N steps 1.845774655; 4N steps 1.845816215; J unchanged at 2N |
| G5 reported bodies admissible with int W <= J | pass |

## Measurements

| family | smallest int W | its drag J | Hoelder cost H | shape charge SC | top half-length | J - int W |
|---|---|---|---|---|---|---|
| M = 1 | 1.864561 | 2.396722 | 1.780571 | 1.514784 | 0.7028 | 0.5322 |
| M = 2 | 1.862931 | 2.405871 | 1.780430 | 1.514370 | 0.6892 | 0.5429 |
| M = 4 | 1.845594 | 2.420771 | 1.766253 | 1.506527 | 0.7096 | 0.5752 |
| M = 8 | (no admissible improvement) | | | | | |

- Every M = 1 start (24, top lengths 0.30 to 0.70) ends at the same value 1.8645609520 to 1e-12, and every
  M = 4 start at 1.84559378 to 1e-12: the minimum within each family is well determined.
- At M = 8 the single run from the embedded body reached int W = 1.830471 but stopped at its iteration cap with
  admissibility slack -2.1e-8, outside the 1e-8 tolerance, so it is not reported as a measurement. It suggests
  that larger M lowers the cap further, by at least 0.015.
- The W-minimising body is not a good body: its drag is 2.42, and W misses 0.58 of it. It has a longer top
  (0.71) and fronts that accelerate both along the axis (2.6) and across it (2.8).
- G4: refining the mesh raises int W of the minimiser slightly (by 2.2e-4 at 4N), so the continuum value of this
  body is about 1.8458; the cap is quoted as 1.846.

## Predictions

| | prediction (before the run) | result |
|---|---|---|
| D1 | all gates pass on the first run (50 %) | held |
| D2 | smallest int W >= 2.0 (55 %) | failed (1.8456) |
| D3 | smallest int W >= 1.8 (80 %) | held |
| D4 | some body has int W at least 1e-3 below the best hull's 2.1451876 (75 %) | held (0.30 below) |
| D5 | the W-minimiser has its own drag J >= 2.16 (50 %) | held (2.4208) |

## What it changes

- W-based floors are not dead but are capped: a perfect proof from W could lift the floor from 1.459 to at most
  about 1.846 (or lower, if larger families pull W down, as the unadmitted M = 8 run suggests). It cannot reach
  2 or close the gap to the record 2.1398.
- W forgets how fast the fronts move compared with each other beyond the water level; the minimiser exploits
  exactly that by accelerating in every direction. A floor aiming near 2 must charge that acceleration.
- Next for floors: measure the global form of C-J (is every body at least 2.0678?) on the zonoid family, which
  has no such blind spot, before any proof attempt.

## Limits

One symmetric family on one mesh, local optimisation from a few dozen starts. The measurement bounds the
infimum of int W from above only. Nothing here is a lower bound; the proved floor 1.459 and the certified record
2.13980345235297630 are unchanged.
