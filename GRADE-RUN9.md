# Grade of arm 9: a lower bound for Newton's problem at infinite height

Written 2026-11-29 at about 07:55 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. Pre-registration: the section "Pre-registered gates and predictions" of
LOWER-BOUND.md (gates L0 and L1, predictions P9a-P9c). It was committed on 2026-11-29 at about
03:00 UTC, before any arm-9 code ran.

## What ran, and who saw what when

* Arm 9 ran on Inspiron from commit 54e460e (the LOWER-BOUND.md commit), with no tracked changes,
  under Python 3.14.4 and mpmath 1.3.0. Tests ran 06:12:08-06:12:52 UTC (exit 0). `lower_bound.py`
  ran 06:12:52-06:26:56 UTC (exit 0, 844 s). stderr was empty.
* The pursuit run that started at 06:07 UTC looked at 06:05 UTC and found no results9 folder, so
  it saw nothing. A read-only copy thread brought the files to the Dell at about 07:07-07:25 UTC.
  This run started at 07:38 UTC, and this grade was written from the copied files (`results9/`,
  committed with it).

## Desk check of the proof, done in this run before grading

We re-read the five proof steps and Lemma 2 of LOWER-BOUND.md line by line. Coarea with the
weight |grad u|^-3 needs |{grad u = 0}| = 0, which holds when J_inf < infinity. A is then
absolutely continuous, with A(0) = pi and A(1) = 0. The Hoelder exponents are 3 and 3/2. The
level line lies in the boundary of K_t because {u >= t} is the closure of {u > t} for t < max u. A
subset of the boundary of a convex set has length at most its perimeter. The change of variable
uses Phi(A(t)), which is Lipschitz because U >= 4. Jensen is applied on an interval of length 1
with s' >= 0. In Lemma 2 the root 1.1283 of 2x^2 - 5.8017x + 4 lies above sqrt(pi - 2) = 1.0685.
We found no error. Bogosel's Theorem 6 (arXiv:2402.05648) was re-read on the arXiv HTML page on
2026-11-29: maximisers are polygons inscribed in the circle, with m sides fixed by
(m-1) sin(2 pi/(m-1)) < 2A <= m sin(2 pi/m) and central angles theta_1 <= theta_2 = ... = theta_m.
This matches Lemma 3. (Bogosel credits Favard, 1929, with a similar statement whose proof he calls
incomplete. The arXiv page lists no journal reference, so we cite the preprint.) This desk check
was done by AI agents. It is not an independent human check, and the adversarial review requested
earlier has not run yet.

## Result

| quantity | value |
|---|---|
| elementary bound (Corollary 1, Q = min(4 + 2a, 2 pi)) | [0.924498250737767, 0.924498250737768] |
| S(Pmax), rigorous lower / upper sums | 1.044484549850708 / 1.044500905162352 |
| Bogosel bound S(Pmax)^3, rigorous lower end | **1.139478304449776** |
| upper sum cubed (how tight the lower sum is) | 1.139531833670313 |
| cells / cells with negative a-length clamped | 202,000 / 0 |
| random convex polygons in the disk: max(P - Pmax), max(P - Q) | -6.9e-7, -7.8e-3 (20,000 trials) |
| radial sanity check (lower sum cubed vs 27 pi/32) | 2.64922 vs 2.65072 |

## Gates

* **L0 (tests): pass.** 10 tests ran in 41.9 s, OK, none skipped (`results9/unittest_lower_bound.txt`).
* **L1 (claimable bound): pass.** consistency=ok. No random polygon beats Pmax or Q (the largest
  excess is negative, so well under 1e-9).

Under the pre-registered wording we therefore claim:

* **min J_inf >= 1.1394**, proved, assuming Bogosel's Theorem 6, with interval arithmetic; no
  human check yet;
* **min J_inf >= 0.9244** (Corollary 1, no outside theorem).

With the certified record body (GRADE-RUN8.md), Newton's infinite-height minimum now lies in

    1.1394 <= min J_inf <= 2.13980345235297630...

The ratio of the two ends is about 1.88. Before this, the best lower bound we could find written
anywhere was 0 (the one-line bound pi/4 = 0.785 from perimeter <= 2 pi and Jensen was not written
anywhere either).

## Predictions (exploratory)

* **P9a (elementary bound 0.92449 to 5 digits): correct as truncated.** The value is 0.9244982...,
  so the first five digits are 0.92449. Rounded to five decimals it would be 0.92450.
* **P9b (1.10 <= bogosel.bound_lo <= 1.16; hand estimate 1.140): correct.** 1.13948.
* **P9c (bound_hi - bound_lo < 1e-3): correct.** 5.4e-5.

## What it means, and what comes next

The bound is far below the record, and we know why (NOTE-ARM10-CEILING.md, NOTE-ARM11-RIGIDITY.md).
Any bound that treats each level set on its own can be tight only for a round body, and round
bodies cost at least 27 pi/32. Raising the floor substantially needs an argument that couples the
heights (arm 11, open). Arm 10, which couples neighbouring level sets, can give at most pi/2. It has
not run yet.

## Files

`results9/` contains RUN-INFO.txt, run9.log, STARTED.txt, DONE9.txt, exit.txt, stdout.txt,
unittest_lower_bound.txt and lower_bound_results.json, copied unchanged from Inspiron. stderr.txt
was empty and is not committed.
