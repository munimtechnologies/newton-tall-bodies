# Note (arm 13s): the node-split area charge inside the three-dimensional programmes

MV2 of Munim, Inc., 2026-12-02. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
**no human has checked this note.** Proved by hand. Code: `arm13s_split.py`; tests: `test_arm13s.py`;
pre-registration: PREREG-ARM13S.md. When this note was committed, none of them had been run, and arm 13c
(PREREG-ARM13C.md) had not reported.

## 1. Where the loss is

Arms 13b (NOTE-ARM13B-DP.md, class C0) and 13c (NOTE-ARM13C.md, every admissible body) charge the cell
[t_k, t_(k+1)] of a transition (j, b, s) -> (j', c, s') with

    E = max over pairs p of [ c_p Dsel_p(d) + G_k(b, s, jc(j); p) ],   d = j - j',

where c_p is the coefficient of the area drop (kappa in arm 13b; k' = kappa - lambda t_(k+1) or kappa - lambda in
arm 13c) and Dsel_p is the worst drop the two area bins allow: (d - 1) h if c_p >= 0, (d + 1) h if c_p < 0. The
cell bound behind it is, for every pair p and every body whose index path uses this transition,

    (C)   int over the cell of J_t dt  >=  c_p (A(t_k) - A(t_(k+1))) + G_k(b, s, jc(j); p)

(Lemma A with Lemma 0, int w = drop, of NOTE-ARM13A-CELL.md; in arm 13c also Lemma F or F2). Replacing the true
drop by Dsel loses |c_p| h in every cell. The arm 13b pilot's hardest paths use kappa between 0.45 and 2.0 in every
cell (GRADE-ARM13B.md), so at nA = 768 (h = 0.0041) the loss is of order 0.04-0.06 on those paths. This is the same
loss that arm 10c removed from the published two-dimensional floor (PREREG-COUPLED-SPLIT.md, Lemma 7).

## 2. Lemma 8 (node split)

Bin j means A in (a_(j-1), a_j], so A(t_k) = a_(j_k) - phi_k with phi_k in [0, h). At t = 0, A = pi and the start
bin is a_nA = A_TOP = nextafter(pi), so 0 <= phi_0 < 1e-15; at t = 1, A = 0 is bin 0 and phi_N = 0. At any node
with j_k = 0 the body is gone and phi_k = 0. The drop of cell k is exactly

    A(t_k) - A(t_(k+1)) = d_k h - phi_k + phi_(k+1)        (up to float rounding of a_j - a_j' = d h).

**Lemma 8.** Fix, for every transition, one pair p = p*(transition): the best pair for the centre drop d h,

    p* = argmax over p of [ c_p d h + G_k(p) ]   (with the same float margins as the plain charge).

Write c_k = c_(p*_k) and G_k = G_k(p*_k) along an index path. For bits beta_k in {0, 1} (beta_0 = beta_N = 0 and
beta_k = 0 wherever j_k = 0) define the split charge of cell k

    S_k(beta_k, beta_(k+1)) = c_k (d_k + beta_(k+1) - beta_k) h + G_k - |c_k| 1e-12 - margin.

Then for every body whose index path is (j_k, b_k, s_k): J_inf >= min over admissible bits of sum_k S_k.

*Proof.* By (C) with p = p*_k in every cell, J_inf >= sum_k [c_k (d_k h - phi_k + phi_(k+1)) + G_k] (minus the
margins). Regroup the phi terms by node: sum_k c_k (phi_(k+1) - phi_k) = sum over k = 1..N-1 of
phi_k (c_(k-1) - c_k) - c_0 phi_0 + c_(N-1) phi_N. The last term is 0 and the one before it is at least
-|c_0| 1e-15, which the absolute margin covers. The middle sum is a linear function of the vector
(phi_1, ..., phi_(N-1)) on the box prod [0, h] (or {0} where j_k = 0), so its minimum over the box is attained at a
vertex, where every phi_k is 0 or h. The true phi lies in the box, so the sum at the true phi is at least the
minimum over vertices, and at a vertex phi_k = beta_k h the regrouped sum equals sum_k S_k. []

The choice p* may depend on anything the transition knows (it is a function of (k, b, s, jc(j), d)); it may not
depend on the bits, because the vertex argument needs fixed coefficients. Taking the best pair for each bit pattern
would make each cell a convex function of phi, whose minimum need not be at a vertex: that variant is unsound and is
not used.

**Corollary (the programme).** Add the bit to the state: (j, b, s, beta). A transition (j, b, s, beta) ->
(j', c, s', beta') costs S(beta, beta') = c* (d + beta' - beta) h + G* (minus margins). Start (nA, R, 0, 0); end
(0, *, *, 0); beta = 0 is forced at every node with j = 0. Every other rule (area, inradius and slope moves,
masks, arm 13c's collapse of s at t = 1/2) is unchanged. The minimum is a lower bound on J_inf over the programme's
class (C0 for 13b, every admissible body for 13c), and so is the larger of it and the plain programme's value.

## 3. What it gains, and what it does not

Along a path with nondecreasing c_k the split loss telescopes to h (c_(N-1) - c_0), against h sum_k |c_k| for the
plain charge. On the arm 13b pilot's hardest path in config B (kappa 0.45 ... 2.0 over 16 cells, sum about 13.7)
that is about 0.006 instead of about 0.056, but the cheapest path of the split programme can be a different path,
so no gain is claimed before the run. The time-grid loss (the 1/N trend, about 0.0366 between N = 12 and N = 16
in the pilot) and the coarse law grids are untouched.

The state doubles and each (b, s) needs four min-plus products instead of one, all on the same cell tables. The
cell tables dominate the running time of arms 13b and 13c, so the cost is modest.

## Prior work

Four web searches on 2026-12-02 (about 08:00 UTC): "Newton minimal resistance problem lower bound infinite height
limit", "Newton's problem of least resistance nonconvex lower bound dynamic programming 2026", "minimal resistance
convex bodies large height asymptotic lower bound J_infty Wachsmuth", "Newton aerodynamic problem tall bodies
certified lower bound inradius level sets". They found no published lower bound for the infinite-height minimum
besides MV2's own repository and articles. Closest outside work: Lokutsievskiy, Wachsmuth and Zelikin
(arXiv:2009.12128; existence, non-radial minimisers, no numerical bound), the survey arXiv:2511.01041, and
arXiv:2608.17783 (an isoperimetric problem for quasi-Finsler metrics, a different question). Tangent-line (subgradient) bounds and adding a bit of state to keep a minimum over a box
exact are standard tools; this use of them is MV2's own. Lemma 7 (PREREG-COUPLED-SPLIT.md) is the same idea for the
published two-dimensional programme.
