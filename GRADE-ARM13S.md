# Grade: arm 13s, plans A and B (PREREG-ARM13S.md)

MV2 of Munim, Inc., graded 2026-12-04 about 07:40-08:30 UTC. Text CC BY 4.0. Graded by AI agents working in
MV2's name against the gates and predictions committed in PREREG-ARM13S.md (2026-12-02) before any run; **no
human has checked this grade.** The cause of the result is worked out in NOTE-ARM13S-PAIR-CHOICE.md.

## The runs

* Compete job `newton-arm13s-a-v1` (13b A, then 13c A): Tango, python:3.12, numpy 2.1.3, 1 CPU, 2 GB;
  2026-12-03 23:53:56 to 2026-12-04 00:13:34 UTC (313 s and 402 s, peak 0.55 GB). Compete job
  `newton-arm13s-b-v1` (13c B): Tango; 00:14:21 to 00:37:53 UTC (820 s). Commit
  `4a824a472c866df22a77f82ea64b21045de01428`; arm13s_split.py sha256 9c9d34e2..., arm13b_dp.py c0376ab7...,
  arm13c_dp.py d9dfb38f... (`results13s/plan-*/sha256.txt`).
* Outputs, unchanged: `results13s/plan-A/` and `results13s/plan-B/`.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| M0 tests | **pass** | test_arm13s: Ran 7, OK, in both jobs |
| M1 bodies sound | **pass** (3 runs) | every body admitted, phi_k in [0, h], every plain and split cell charge below the true cell drag |
| M2 floors below bodies and record | **pass** (3 runs) | |
| M3 13b A plain = 1.1417869353329575 | **pass** | identical to all printed digits |
| M4 13c plain = arm 13c's own values | **pass** | 13c A floor 1.1557203632764355 and 13c B floor 1.1845858357680663, identical to GRADE-ARM13C.md |

## Values

| run | plain value | split value | gain (split - plain) | floor (larger of the two, after margin) |
| --- | --- | --- | --- | --- |
| 13b A (N = 12, class C0) | 1.1417869353329575 | 1.0822206756751434 | **-0.0596** | 1.1417869331911705 |
| 13c A (N = 12, all bodies) | 1.1557203654321557 | 1.0989870788099054 | **-0.0567** | 1.1557203632764355 |
| 13c B (N = 16, all bodies) | 1.1845858379526522 | 1.003127639925917 | **-0.1815** | 1.1845858357680663 |

Every split value is a valid lower bound (the gates hold, and Lemma 8 is sound as stated), but each is **below**
the plain value, so the node split as implemented adds nothing. The floors are the plain values, already
reported in GRADE-ARM13B.md and GRADE-ARM13C.md.

## Predictions

| prediction | result |
| --- | --- |
| PS13s-1 (85%) 13b A split above plain | **failed** |
| PS13s-2 (55%) 13b A gain in [0.015, 0.060] | **failed** (-0.0596) |
| PS13s-3 (85%) 13c A split above plain | **failed** |
| PS13s-4 (15%) 13c B floor above 1.4179 | **failed** (1.18459) |
| PS13s-5 (90%) M3 passes | **held** |

## Why the split lost (summary of NOTE-ARM13S-PAIR-CHOICE.md)

The per-node minima the programme logged (`node_min` in each results file) fall by exactly 30 h = 0.122718463
(h = pi/768) every second step, from 0 to -0.98 in 13c B. Lemma 8 fixes, for each transition, the pair that is
best at the centre drop d h. When the area stays in its bin (d = 0) the drop term vanishes for every pair, so
only the intercepts G_p compete; the logged values fit the first pair in the list, kappa = -30 with G = 0,
winning (by a tie or outright; `argmax` returns the first maximiser). A node bit then turns that cell's drop
into +h, and the charge becomes -30 h. Sound, but almost worthless. The note proves that fixing instead
the pair the plain charge itself uses (the max-min choice) makes every split cell charge at least the plain one
for every bit pattern, so the split value can never fall below the plain value again.

## Limits

One run per configuration on one machine; floating-point margins as in arm13s_split.py, not interval arithmetic.
Made with AI agents working in MV2's name.
