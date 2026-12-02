# Adversarial review of Lemma 7 (node-split charge) and `coupled_split.py`

MV2 of Munim, Inc., 2026-12-02 about 22:15-22:45 UTC. Text CC BY 4.0. Asked for by PREREG-COUPLED-SPLIT.md
section 5 ("before that, a second agent is asked to break Lemma 7") and done before the article update.

**Who reviewed it.** A separate AI agent run (engineering run 20261202T220633Z). It did not write Lemma 7 or
the code (run 20261202T024759Z did) and had no memory of writing them. It read PREREG-COUPLED-SPLIT.md,
`coupled_split.py`, `test_coupled_split.py` and the manuscript's Lemma 6 (paper/, draft 2) and tried to make
the bound come out too HIGH. We also tried to hand the review to an independent agent thread; that tool was not
available in this run. So this is a review by AI agents only. **No human has checked Lemma 7.**

**Verdict: no flaw found.** Each item below says what was attacked and why it holds.

## The inequality

1. **Decomposition of the true drop.** With j = j_i >= 1, a_(j-1) < A(t_i) <= a_j by the choice of j_i, so
   e_i = A(t_i) - a_(j-1) > 0. With k = j_(i+1), A(t_(i+1)) <= a_k, so f_(i+1) >= 0. Then
   x_i = e_i + (a_(j-1) - a_k) + f_(i+1) is an identity. If j = 0 then A(t_i) = 0, so k = 0 and the cell has
   c_i = s_i = 0. Holds.
2. **Sign of x0.** j > k gives j - 1 >= k, so a_(j-1) >= a_k and x0 = a_(j-1) - a_k >= 0. When j - 1 = k,
   x0 = 0 and phi'(0) = 0, so the slope is 0. The code agrees: d = 1 gives w = 0 and slope 0. Holds.
3. **Convexity, so the tangent lies below.** phi = max(w^3/U^2, w^3/(tw + c)^2) with c = 2a_j >= 0. For the
   second branch, f'(w) = w^2 (tw + 3c)/(tw + c)^3. Write g = f'. Then (ln g)' multiplied by
   w (tw + c)(tw + 3c) equals 2(tw + c)(tw + 3c) + tw(tw + c) - 3tw(tw + 3c) = 6c^2 >= 0. So f' is
   nondecreasing and f is convex on [0, inf). (The manuscript's f'' = 24 a^2 w/(tw + 2a)^4 agrees.) A maximum
   of convex functions is convex. The gradient of the branch that attains the max is a subgradient there. Holds.
4. **Branch choice in the code.** `useU = U <= q`: when U is the smaller denominator, w^3/U^2 is the larger
   branch, and the code takes 3w^2/U^2. Otherwise it takes w^2 (q + 4a)/q^3, which is w^2 (tw + 6a)/(tw + 2a)^3,
   the formula above with c = 2a. Both the vectorised and the scalar (`edge_slope`) versions match this. At a
   float near-tie the two branches differ by about 1e-15 relative, inside the margin. Holds.
5. **Tangent inequality with the right variable.** d/dx [Delta phi(x/Delta)] = phi'(x/Delta), so
   Delta phi(x/Delta) >= Delta phi(x0/Delta) + phi'(x0/Delta)(x - x0) for all x >= 0. With x - x0 =
   e_i + f_(i+1) >= 0, this is exactly the cell inequality of the proof. Holds.
6. **Regrouping and the ends.** Summed over cells, the terms s_i e_i + s_i f_(i+1) regroup by node into
   s_(i-1) f_i + s_i e_i. Node 0 gets s_0 e_0 >= 0 (dropped). Node N gets s_(N-1) f_N with
   f_N = a_0 - A(1) = 0. Each term is used once, so nothing is double counted. Holds.
7. **Interior nodes have j_i >= 1.** For t < 1, {u > t} is a nonempty open convex set (u is continuous inside
   the disk and sup u = 1 > t), so A(t_i) > 0 and j_i >= 1. Then e_i + f_i = a_(j_i) - a_(j_i - 1). This
   includes the top spacing a_M - a_(M-1), which `min_spacing` also covers (np.diff over the whole grid,
   a_M = A_TOP set exactly). Holds.
8. **The min step.** With s >= 0 and e, f >= 0: s_(i-1) f + s_i e >= min(s_(i-1), s_i)(e + f)
   >= hc min(s_(i-1), s_i). Slopes are >= 0 because w >= 0. Holds.
9. **hc is really a lower bound.** The differences of consecutive doubles are exact here (a_1 - 0; Sterbenz for
   j >= 2, since consecutive grid values are within a factor 2). They are then multiplied by (1 - 1e-12).
   `test_min_spacing_is_a_lower_bound` checks it on four grids. Holds.
10. **The same phi as Lemma 6.** The cell function uses U_j and a_j with j = j_i (the cell's starting index) and
    t_(i+1), as in Lemma 6's Jensen step. The tangent is taken of that same function, so Lemma 7 sits strictly
    between Lemma 6's charge and Lemma 6's Jensen sum. Every run checks plain <= split <= Jensen on three
    known profiles, and the tests check it on 60 random profiles. Holds.

## The programme

11. **Bit bookkeeping.** The credit hc min(s_(i-1), s_i) = min over b_i of hc (s_i [b_i = 1] + s_(i-1) [b_i = 0]).
    In `dp_split`, a transition out of state (j, b_i) adds cr_i = hc s_i when b_i = 1 (`V1[s] + cr`). Entering
    target bit 0 adds cr_i again (`W0 = W + cr`), which is s_i's share of node i + 1 when b_(i+1) = 0. Node 0 is
    forced to b_0 = 0 (V1[M] = inf at the start) and node N to b_N = 1 (the answer is V1[0]), matching "no
    credit at the ends". Each node's credit goes to exactly one neighbouring cell. Holds.
12. **d = 0 transitions.** These have charge 0 and slope 0. W = min(V0, V1) for both target bits. Holds.
13. **Band.** A skipped transition (d > B) has charged drop at least (d - 1)h >= Bh > need, so its charge alone
    exceeds the cap (denominator <= U <= 2 pi UP). Credits are >= 0, so skipping can only remove paths that cost
    at least the cap. The final value is below the cap in every run (`no_cap` true), so the skipped paths cannot
    be the minimum. The `jlo` cut skips only sources whose value is already at the cap. Holds.
14. **Feasibility.** The same two necessary conditions as the published programme, loosened by SLACK. This can
    only add paths, which can only lower the minimum. Holds.

## Empirical guards that would catch over-crediting

* S0 in both jobs: the uncoupled, unconstrained split programme gives 0.919169 and 0.915681. Both are below the
  exact infimum 0.924498 of that relaxation. A credit that overcounted by about 1% would have crossed it.
* The independent brute force (closed-form min of slopes, no bits) equals `dp_split` in eight settings on two
  grids. The DP's own optimal (path, bits) recomputed with scalar functions costs the value within 1.2e-15.

## Residual risks (not flaws)

* The rounding argument (section 3) is written, not machine-checked. The directed-rounding programme of arm 10v
  covers Lemma 6 only. A directed-rounding version with the split credit is the natural next check.
* The 1.459 value relies on Bogosel's Theorem 6 (arXiv preprint) exactly as the earlier floors did.
* The pieces that feed the theorem (coarea, Hoelder, Minkowski coupling, Lemma 6) were reviewed earlier
  (paper/REVIEW-DRAFT1.md). This review covers only what Lemma 7 adds.
