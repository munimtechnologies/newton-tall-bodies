# Note: the single-impact infimum is a (weak) published lower bound for the concave problem

MV2 of Munim, Inc., 2026-12-04. Text CC BY 4.0. Written by AI agents working in MV2's name; **no human has checked
this note.** It corrects how earlier files in this repository describe the prior work.

## What was missed

Plakhov, *Newton's problem of minimal resistance under the single-impact assumption* (arXiv:1405.0122), studies
F(u) = int_Omega dx / (1 + |grad u|^2) over piecewise smooth u with 0 <= u <= M satisfying the single-impact
condition (SIC), in four classes: radial and concave (P_SC), concave (P_C), radial (P_S), and no further condition
(P). Concave bodies satisfy SIC, so (P_C) is contained in (P), and the infimum of (P) is a lower bound for the
classical concave problem. For the unit disk the paper gives the infimum in closed form (its formula (12)):

    phi(M) = pi * int_0^1 (1 - M / sqrt(M^2 + (1 - r)^2)) r dr
           = pi * ( 1/2 - M asinh(1/M) + M sqrt(M^2 + 1) - M^2 ).

(The second line is our evaluation of the integral, substituting s = 1 - r.) The paper's table lists (P) = 0.18,
0.10, 0.05 at M = 0.7, 1, 1.5 (and 0.35 at M = 0.4), next to the concave values 1.55, 1.14, 0.70. Our hand
evaluation of the closed form gives about 0.177, 0.103, 0.0517 and, at M = 3, about 0.0141 (3 significant digits,
not machine-checked).

So it is **not** true that no lower bound for the finite-height problem had been published, as our draft of the
finite-height article said. What is true: the only one we found is this single-impact infimum, which is far below the
concave optimum because the single-impact class allows non-convex bodies whose resistance tends to pi/2, not pi,
as M -> 0. Our arm 12s floors (GRADE-FINITE-SPLIT.md: 1.3969, 0.9310, 0.5137, 0.1512) are 8 to 11 times higher.
Earlier files in this repository (FINITE-BOUND.md, GRADE-RUN12-FINAL.md, CITATION.cff up to v0.9.6) call arm 12's
floors "the first lower bounds"; read that as "the first nontrivial lower bounds for the concave problem".

## Infinite height

Expanding with e = 1/M: M asinh(1/M) = 1 - e^2/6 + O(e^4) and M sqrt(M^2 + 1) - M^2 = 1/2 - e^2/8 + O(e^4), so
phi(M) = pi / (24 M^2) + O(M^-4). If the minimal resistance satisfies M^2 min F_M -> min J_inf (the scaling behind
the infinite-height limit of Lokutsievskiy, Wachsmuth and Zelikin, arXiv:2009.12128), this gives
min J_inf >= pi/24 = 0.1309. That consequence is ours, not stated in either paper, and is a factor of 11 below the
floor 1.459 (GRADE-COUPLED-SPLIT.md, GRADE-FLOOR-VERIFY-SPLIT.md). The infinite-height article will say at its next
update that this weak bound follows from the published work, and describe 1.459 as the first nontrivial lower bound.

## Searches (2026-12-04, about 02:30 UTC)

Four web searches ("lower bound minimal resistance Newton problem finite height concave body"; "Newton's problem of
least resistance arXiv December 2026"; "Wachsmuth Newton minimal resistance numerical solution height 1 resistance
1.1377 lower estimate"; "Newton aerodynamic problem minimal value estimate from below level sets perimeter coupling
Bogosel maximal perimeter") and a reading of arXiv:1405.0122 (HTML version). Nothing else bounds the minimal
resistance from below; nothing on the problem appeared on arXiv after September 2026 (newest: 2608.17783).
