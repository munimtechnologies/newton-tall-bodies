# Grade: arm 17a, the ridge ceiling and what the sharper charges see

MV2 of Munim, Inc. Graded 2026-12-09. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM17A.md (2026-12-07). Reasoning: NOTE-ARM17-RIDGE.md.

Run: compete job `newton-arm17a-v1`, 2026-12-08 18:57-19:05 UTC, python 3.12, numpy 2.1.3, 1 CPU, repo commit
182d3e9a6b3a3a23c2532d4532e22bc75d98215b. Output: `results17a/` (stdout.txt, unittest_ridge_shape.txt,
arm17a_out/ridge_shape_results.json, sha256.txt, COMMIT.txt). First run; nothing was re-run or changed.

## Gates

| gate | result |
|---|---|
| T0 unit tests (16) | pass |
| T1a hull J = closed form, T1b hull H = closed form, T1c area integral = pi | pass |
| T2 shape charge and water-filling charge exact on hull bodies (1e-8) | pass |
| T3a v >= g everywhere, T3b H <= W <= F and SC <= W per level | pass |
| T4a record J reproduced, T4b record H matches arm 14, T4c apex J exact | pass |
| T5a path cost with Bogosel's bound >= 1.459, T5b with the elementary bound >= 1.440 (all bodies, 49 scanned ridges) | pass |
| T6 grid convergence (record and B_1) | pass |

All gates passed, so both outcome rules apply.

## Outcomes (rules fixed in the pre-registration)

**Ceiling: "exhausted".** R = H(B_1) = 1.483003 on the fine grid (4096 normals, 2000 levels; 1.483004 on the
coarse grid). The full-diameter ridge is a real body with true cost J = 2.520650 (closed form 5 pi/2 - 16/3 =
2.520648) whose Hoelder path cost is 1.4830. A lower bound that charges each level line by Hoelder's inequality
therefore proves at most 1.4830, which is 0.0240 above the published floor 1.459. We build no further arm that only
sharpens perimeter or path constraints.

**Pointwise charge on the record: "sees".** On the certified record body (J = 2.139796 on this grid, H =
1.776646) the water-filling charge W, given the body's true level sets, is 2.125047. It captures cW = 0.9594 of
the Hoelder loss J - H = 0.363150. The cruder shape charge SC (v replaced by g everywhere) is 2.116699, capture
0.9364. Both are exact on every hull body (capture 1.000000). The lemma term 2mV captures 0.6703.

## Numbers

| body | J | H | W | SC | H + lemma | lemma capture |
|---|---|---|---|---|---|---|
| B_0 (cone) | 3.141593 | 3.141593 | 3.141593 | 3.141593 | 3.141593 | n/a |
| B_0.25 | 2.415284 | 2.345073 | 2.415284 | 2.415284 | 2.391578 | 0.6624 |
| B_0.5 | 2.153024 | 1.860978 | 2.153024 | 2.153024 | 2.056138 | 0.6683 |
| B_0.55527 (best hull) | 2.145188 | 1.785923 | 2.145188 | 2.145188 | 2.026969 | 0.6709 |
| B_0.75 | 2.229812 | 1.594779 | 2.229812 | 2.229812 | 2.029652 | 0.6848 |
| B_0.9 | 2.386629 | 1.512479 | 2.386629 | 2.386629 | 2.125113 | 0.7008 |
| B_1 (ridge) | 2.520650 | 1.483003 | 2.520650 | 2.520650 | 2.224579 | 0.7147 |
| offset apex (0.4, 0, 1) | 3.895576 | 3.141593 | 3.895576 | 3.895576 | 3.644248 | 0.6667 |
| record (150 points) | 2.139796 | 1.776646 | 2.125047 | 2.116699 | 2.020082 | 0.6703 |

Record body by height (tenths of the height): the water-filling charge loses almost nothing below t = 0.5
(J - W <= 0.0004 per tenth) and 0.0015 to 0.0041 per tenth above it; 26.6% of the record's level-line length
is not on the hull of the disk and the top segment.

Exploratory scan (49 two-level ridges, 1024 normals, 400 levels): smallest H = 1.483006 at a = 1, z1 = 0.3
(the ridge itself within grid error); smallest H + lemma = 2.020129 at a = 0.7, z1 = 0.3.

## Predictions

| | prediction | probability | result |
|---|---|---|---|
| D1 | all gates pass on the first run | 65 % | held |
| D2 | R in [1.478, 1.488] | 85 % | held (1.483003) |
| D3 | cW >= 0.8 on the record; cW >= 0.9 | 75 %; 50 % | held; held (0.9594) |
| D4 | lemma capture on B_1 in [0.65, 0.77] | 80 % | held (0.7147) |
| D5 | a scanned two-level ridge has H below H(B_1) by more than 0.005 | 50 % | did not happen (no scanned ridge is below B_1) |
| D6 | smallest H + lemma over all bodies run >= 1.9 | 70 % | held (2.020082, the record body) |

## What it means

1. The Hoelder family of floors is finished at about 1.483. The floor 1.459 sits within 0.024 of the best that
   method can ever prove.
2. Two charges that keep the direction of travel do far better on real bodies: on everything run here, the
   smallest value of H + lemma is 2.0201 and the smallest water-filling charge is 2.1250, against 1.4830 for H.
   These are values on particular bodies, not floors: a floor needs the minimum of the charge over all bodies,
   with only what a proof can carry. They show where a proof has room.
3. The record's loss over the water-filling charge (0.0147) sits in the upper half of the body, where fronts
   speed up. Arm 18a measures that acceleration (GRADE-ARM18A.md).

## Limits, and why two columns coincide

One family of hull bodies, one offset cone and one record body; the scan is coarse. The ceiling statement concerns
bounds whose level charge is at most the Hoelder charge and says nothing about other charges. The polygons carry
an O((2 pi/K)^2) error and the midpoint rule an O(dt) error at kinks of v.

The columns C_bog and C_elem (the body's own path cost under the two perimeter bounds) print the same value on
every body of this run, and on hull bodies they equal H. This is the behaviour GRADE-ARM14.md already found on
the record body: the perimeter bound that binds is the coupling P <= t w + 2A, which both variants share, and
Bogosel's bound never binds. On a segment hull the coupling is an equality at every height (A = pi (1 - t)^2 +
4 a t (1 - t), w = -A', and t w + 2A = 2 pi (1 - t) + 4 a t = P), so C = H there. Gate T5 only needs the columns to
stay above the published floors, which they do (smallest: 1.483003 on B_1; 1.768108 on the record).

Nothing here changes the proved floor 1.459 or the certified record 2.13980345235297630.
