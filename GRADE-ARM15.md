# Grade: arm 15, can moment information see the record body's Hoelder loss?

MV2 of Munim, Inc. Graded 2026-12-09. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it. Pre-registration: PREREG-ARM15.md (2026-12-05).

Run: compete job `newton-arm15-v1`, 2026-12-09 05:18-08:45 UTC (the job waited in the queue since 2026-12-08),
python 3.12, numpy 2.1.3, 1 CPU, peak memory 0.55 GB, repo commit 182d3e9a6b3a3a23c2532d4532e22bc75d98215b.
Output: `results15/` (stdout.txt, unittest_moment_variance.txt, arm15_out/moment_variance_results.json,
sha256.txt, COMMIT.txt). First run; nothing was changed.

## Outcome: no claim (gate M4 failed)

| gate | result |
|---|---|
| K0 unit tests (10) | pass |
| M1 J reproduced within 2e-3 | pass (2.139799664) |
| M2 area integral = pi within 1e-3 | pass (3.141591492) |
| M3 polar-moment transport identity within 2e-3 on both grids | pass (-6.4e-7, -1.7e-7) |
| M4 B_G1 <= B_G2 <= B_G4 <= V at every level, both grids and both controls | **FAIL** on the fine grid |
| M5 cone: no variance | pass |
| M6 offset apex: moments capture everything within 1e-3 | pass (0.999999) |
| M7 grid convergence | pass |

The pre-registration says a failed gate means no claim, so the decision rule is not applied and prediction B1
(every gate passes, 70 %) failed. Predictions B2-B6 are not graded.

What failed: the ordering is a theorem (nested polynomial spans), so a violation is numerical. It holds at every
level on the coarse grid (4096 normals, 2000 levels) and in both controls, and breaks at one or more levels of
the fine grid (8192, 4000). The largest ratio B_G4 / V on the fine grid is 0.9999996, so the failing comparison is
B_G1 <= B_G2 or B_G2 <= B_G4, not the bound against V. The programme does not record which level or by how much.
The likely cause, not verified: on thin level sets near the top the degree 1-2 and degree 1-4 families are
evaluated in whitened coordinates with small eigenvalues dropped, and after dropping, the spans are no longer
exactly nested, while G1 = |x|^2 is evaluated directly.

## Numbers measured (reported, not claimed)

| grid | J | H | lemma 2mV | MOM_G1 | MOM_G2 | MOM_G4 |
|---|---|---|---|---|---|---|
| 4096 x 2000 | 2.139795932 | 1.776645956 | 0.243436285 | 0.234800228 | 0.240034003 | 0.241937475 |
| 8192 x 4000 | 2.139799664 | 1.776645762 | 0.243438712 | 0.234800965 | 0.240034444 | 0.241937546 |

The totals are ordered on both grids and agree between grids to 1e-6. Taken at face value they say that the
single polar moment |x|^2 sees 96.5 % of the lemma's variance term on the record body (64.7 % of the Hoelder
loss), and degree-4 moments 99.4 %. These figures are far above what was predicted (B2 asked for 25 %), but with a
failed gate they stay a measurement without a claim.

## What we do with it

We do not re-run arm 15 now. A repair would be code only (record the level and size of any order violation; build
the three families in one nested basis), and the run takes 3.4 hours. The reason to wait is that the question it
serves has moved: arm 16a already showed that carrying the polar moment (about the disk centre) as a state of
the floor programme gains exactly zero on its own optimal paths (GRADE-ARM16A.md; the cheapest path stays close
to the full-diameter ridge), and arm 17a shows that Hoelder-type floors end near 1.483 (GRADE-ARM17A.md). A
measurement on one body, even a clean one, does not change either fact. If a later floor design carries moments again, arm 15 is repaired and re-run as -v2
first.

Nothing here changes the proved floor 1.459 or the certified record 2.13980345235297630.
