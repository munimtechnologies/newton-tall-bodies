# Adversarial review of manuscript draft 1, and what draft 2 changes

Date: 2 December 2026 (about 21:00-21:40 UTC). Reviewer: AI agents working in the name of MV2 of
Munim, Inc. This is a self-review, not a human expert check. Text CC BY 4.0.

Draft 1 is `paper/newton-infinite-height-bounds.tex` at commit 1184fa9 (release v0.9.2). The
review re-derived every analytic step by hand (the dynamic-programme evaluation itself was not
redone; that is the job of arm 10v), with special attention to anything that could make a
published bound too HIGH. **No error that affects any published number was found.** The floors
1.426 and 1.442, the closed forms pi/4 and 0.92449, 27 pi/32, the pi/2 ceiling and the
screwdriver value 2.1452 all re-check. Four gaps in rigour or wording were found and are closed
in draft 2.

## What was checked and passed

| Item | Check |
|---|---|
| Lemma 2.1 (coarea) | A(t) = int_t^1 int_{u=s} 1/|grad u| ds with integrand in L^1 (total = area of the disk), so A is absolutely continuous; A(0) = pi because grad u = 0 a.e. on {u = 0}. Draft 2 writes this out. |
| Lemma 2.2 (Hoelder) | exponents 3 and 3/2; (int g^-1)^3 <= (int g^-3) L^2. |
| Lemma 3.1 in draft 1, 3.2 in draft 2 (elementary Q) | triangles give w <= 2a/d; isodiametric d >= 2 sqrt(a/pi); roots of 2x^2 - 5.8017x + 4 are 1.1284 and 1.7725, and sqrt(pi - 2) = 1.0685. |
| Bogosel small-area expansion | thin isosceles triangle with apex angle 2 eps: P = 4 cos(eps/2) + 2 sin eps, area ~ 2 eps, so P = 4 + a - a^2/8 + O(a^3). |
| Proposition 1.3 (closed forms) | 1.5((2 pi)^(1/3) - 4^(1/3)) = 0.38685, 2(2 pi)^(-2/3) = 0.58737, cube of the sum 0.92449; radial optimum u = 1 - |x|^(4/3) gives 27 pi/32. |
| Lemma 5.1 (Minkowski) | mixed area of K with the unit disk is P/2; the limit s -> t gives P <= t(-A') + 2A. |
| Lemma 5.2 (profile constraints) | (ii): (1 - mu) s + mu (1 - eps) = t exactly for mu = (t - s)/(1 - eps - s). |
| Lemma 6.1 (finite problem) | charged drop <= true drop; Jensen for convex phi; both constraints weaken in the safe direction, including k = 0 and t_{i+1} = 1. |
| Ceiling | stadium identity 2 pi (1 - s) + 4 s - pi (2 - t) = (4 - pi) s^2 re-derived; integral of pi/(2 - t)^2 over [0, 1] is pi/2. |
| Grid top | coupled_bound.py sets a[M] = A_TOP = nextafter(float(pi), 4) explicitly, so a_M > pi and a_{M-1} < pi. |
| Screwdriver | (1/2) int (1 - l|cos|)^3 dtheta + 2l = pi - 4l + (3 pi/2) l^2 - (4/3) l^3; minimum at l = 0.5552, value 2.1452. |

## Gaps closed in draft 2

1. **Monotonicity of P_max was attributed to Bogosel, and the theorem assumed a nondecreasing U.**
   New Lemma (monotonicity) proves P_max nondecreasing with no outside result: for K in the closed
   disk, (1 - mu) K + mu D contains K and its area runs continuously from |K| to pi. Theorem 5.3 is
   now stated with P_max itself, and the finite lemma takes *any* numbers U_j >= P_max(a_j). This
   matters for the code: the Bogosel table is computed by bisection in floating point, and its
   entries were never proved to be monotone in j. With the new lemma they need not be. The Bogosel
   input is now used only for "the family polygon at area a' is a maximiser", nothing about how
   perimeter varies along a family.
2. **The ceiling proposition carried an unnecessary hypothesis** (U at most min(4 + 2a, 2 pi)). It
   holds for every U >= P_max and for every finite problem; draft 2 says so and spells out why
   c_i never exceeds the true cell cost along the ceiling profile.
3. **Edge case j = 0 in the finite lemma.** "A(t_i) > a_{j-1}" fails when j = 0, but then k = 0 and
   the charge is 0, so nothing changes. Now stated.
4. **Hull formula in the discussion.** J = (1/2) int (1 - h_T)^3 dtheta + (1/2) int (1 - h_T)^3 dS_T
   counts only the sides of the hull of the disk and a top set T. For a T with interior (say a disk)
   it returns a finite number although the flat top makes J infinite. Draft 2 restricts it to T with
   empty interior (a point or a segment), which is all the screwdriver check uses.

Also added: a paragraph on the "water-filling" form of the pointwise inequality v >= (1 - h_t)/t.
It beats Hoelder exactly when K_t fails to contain the centred disk of radius 1 - tw/P, which is
the inradius condition behind arms 13a-13s seen from the other side. It is a remark, not a result.

## Not changed

No number, table entry or claim changed. Remark "verification in progress" stays: the
directed-rounding re-check (PREREG-FLOOR-VERIFY.md, arm 10v) has still not run (queued for shared
compute since 2 December). Draft 2 has still not been compiled (the run had no TeX installation).
