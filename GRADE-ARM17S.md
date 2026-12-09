# Grade: arm 17s, numerical check of the splittings (A), (B), (C)

MV2 of Munim, Inc. Graded 2026-12-09. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM17S.md (2026-12-08). Reasoning: NOTE-ARM17-SPLIT.md.

Run: compete job `newton-arm17s-v1`, 2026-12-08 20:04-20:15 UTC, python 3.12, numpy 2.1.3, 1 CPU. Output:
`results17s/split_identity_results.json` and `results17s/stdout.txt`. First run; nothing was changed.

## Outcome: confirmed

| gate | result |
|---|---|
| T0 unit tests | pass (exit 0) |
| S1 all six bodies valid | pass |
| S2 (A), (B), (C) equal the direct J within relative 1e-9 | pass (largest relative error 2.6e-14) |
| S3 acceleration integrand >= -1e-12 everywhere | pass |
| S4 acceleration term zero on the three hull bodies | pass (0 to printed precision) |
| S5 acceleration term > 1e-6 on the three time-warped bodies | pass (7.99, 34.69, 6.13) |
| S6 hull formula = pi - 4l + 1.5 pi l^2 - (4/3) l^3 at six l (1e-12) | pass (largest error 4.4e-16) |
| S7 ridge J = 5 pi/2 - 16/3, first term of (A) = 5 pi/8 - 4/3 (1e-12) | pass (2.520648300641; 0.630162075160) |
| S8 offset cones a = 0, 0.3, 0.6: J = pi (1 + 1.5 a^2) | pass |

## Predictions

| | prediction | result |
|---|---|---|
| D1 | Jensen bound of the first term of (A) on the ridge in [0.55, 0.60] | held (0.590603) |
| D2 | first term of (A) is 50-100 % of J on `warped_ellipse_t2` | held (77.05 %) |
| D3 | on the three warped bodies the top term of (C) is negative and the acceleration term exceeds 1 | held (top -13.13, -48.73, -9.64; acceleration 7.99, 34.69, 6.13) |

## Reading the table of bodies correctly

Four of the six test bodies have a top of positive area (an ellipse). Their printed J is the integral over the
side surface only, which is the quantity the three identities are about. A flat top costs infinitely much in the
infinite-height functional, so these bodies are not competitors: values such as 1.377 (`hull_ellipse`) and 1.505
(`disk_plus_thin_ellipse`) do not contradict the proved floor 1.459, which is for bodies whose top has no area.

## What it means

The three splittings of NOTE-ARM17-SPLIT are identities to rounding error on smooth bodies that are not hulls, and
the acceleration term of (C) behaves as stated: zero on hulls, positive when level sets are time-warped. Arm 18a
then shows the limit of (C) as a tool: on the record body the top term is about -30 and the acceleration term
about +26 (GRADE-ARM18A.md), so (C) expresses a drag of 2.14 as a difference of two numbers more than ten times
larger.

Nothing here is a bound. The proved floor 1.459 and the certified record 2.13980345235297630 are unchanged.
