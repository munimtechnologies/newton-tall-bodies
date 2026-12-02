# Pre-registration (arm 10c): a node-split charge that gives back the area-grid loss of the published floor

MV2 of Munim, Inc., 2026-12-02 (written about 03:00-04:00 UTC). Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; **no human has checked this file or the proof below.**
Code: `coupled_split.py`; tests: `test_coupled_split.py`. When this file was committed, neither had been run
(the run that wrote them had no shell). No output of arm 10b (PREREG-COUPLED-FINE.md, finer area grids) or
of this arm had been seen by anyone.

## 1. The question

The published floor **min J_inf >= 1.417 for every admissible body** (assuming Bogosel's Theorem 6;
munimtech.com/research/newton-infinite-height-lower-bound, DOI 10.5281/zenodo.24629895; COUPLED-BOUND.md)
is the minimum of the finite problem of Lemma 6 on a grid of N = 200 heights and M = 16,000 area cells.
PREREG-COUPLED-FINE.md (arm 10b, filed and waiting for compute) explains why that grid loses a fixed share
of every path: each cell is charged with the drop lower bound a_(j-1) - a_k, so along any index path the
charged drops add up to about pi - N h (h = pi/M) instead of pi. Arm 10b attacks the loss by brute force
(4 times more area cells, 16 times more work). **Arm 10c removes it to first order on the published grids**,
with one more inequality and one extra bit of state per node.

## 2. Lemma 7 (node-split charge)

Notation as in COUPLED-BOUND.md, Lemma 6: times 0 = t_0 < ... < t_N = 1, cell lengths Delta_i, area grid
0 = a_0 < ... < a_M with a_(M-1) < pi < a_M, a_(-1) = 0; for a body, j_i = the smallest index with
a_(j_i) >= A(t_i). In cell i (j = j_i, k = j_(i+1)) put

    phi_i(w) = w^3 / min(U(a_j), t_(i+1) w + 2 a_j)^2,   x0_i = max(0, a_(j-1) - a_k),
    c_i = Delta_i phi_i(x0_i / Delta_i)           (the published charge),
    s_i = a subgradient of phi_i at x0_i / Delta_i   (s_i = 0 when x0_i = 0 or j = k).

Let hc be a lower bound for every spacing a_j - a_(j-1), j = 1..M. Then for every admissible body with
sup u = 1,

    J_inf(u) >= sum_(i=0)^(N-1) c_i + hc * sum_(i=1)^(N-1) min(s_(i-1), s_i).                 (7)

*Proof.* Let x_i = A(t_i) - A(t_(i+1)) >= 0 be the true drop. Lemma 6's first step (Jensen; unchanged) gives
J_inf(u) >= sum_i Delta_i phi_i(x_i / Delta_i). Write e_i = A(t_i) - a_(j_i - 1) and f_i = a_(j_i) - A(t_i).
By the choice of j_i both are >= 0, and

    x_i = e_i + (a_(j-1) - a_k) + f_(i+1).

If j > k then x0_i = a_(j-1) - a_k >= 0 and x_i - x0_i = e_i + f_(i+1) >= 0. phi_i is convex on [0, inf)
(COUPLED-BOUND.md, after Theorem 2: the maximum of two convex functions), so its tangent line at
x0_i / Delta_i lies below it on [0, inf):

    Delta_i phi_i(x_i / Delta_i) >= c_i + s_i (e_i + f_(i+1)).

If j = k then c_i = 0 and s_i = 0 and the same inequality reads Delta_i phi_i >= 0. Sum over cells and regroup
the terms by node. Node 0 contributes s_0 e_0 >= 0 (dropped). Node N contributes s_(N-1) f_N = 0, since
A(1) = 0 = a_0. An interior node i (1 <= i <= N-1) contributes s_(i-1) f_i + s_i e_i, where e_i + f_i =
a_(j_i) - a_(j_i - 1) >= hc because A(t_i) > 0 forces j_i >= 1. With s >= 0 and e_i, f_i >= 0,
s_(i-1) f_i + s_i e_i >= min(s_(i-1), s_i)(e_i + f_i) >= hc min(s_(i-1), s_i). QED.

**The minimum over a body's index path of the right side of (7) is a dynamic programme.** The node term is
the minimum of a linear function on a segment, attained at an end: hc min(s_(i-1), s_i) = min over a bit
b_i of hc (s_i [b_i = 1] + s_(i-1) [b_i = 0]). So the right side of (7) is the minimum over bits of a sum of
cell charges c_i + hc s_i [b_i = 1] + hc s_i [b_(i+1) = 0], with b_0 = 0 and b_N = 1, and the minimum over all
index paths that satisfy Lemma 6's two necessary conditions AND over all bits is a lower bound for min J_inf.
`dp_split` computes it on states (area index, bit). With hc = 0 it is exactly the published programme.

**Band and cap.** Credits are nonnegative, so Lemma 6's band argument (a transition whose drop lower bound is
at least d*(c) costs at least c by itself) and the clipping of values at the cap c = 1.75 are unchanged
(PREREG-COUPLED-FINE.md, "Cap"; every coupled value is at most the charge of the path A = pi (1 - t), which
is at most its relaxation cost pi/2, NOTE-ARM10-CEILING.md).

**Subgradient.** phi_i = max(w^3/U^2, w^3/(t w + 2a)^2). The code uses the gradient of the branch with the
smaller denominator: 3 w^2/U^2 if U <= t w + 2a, else w^2 (t w + 6a)/(t w + 2a)^3. At a float near-tie the
chosen branch may differ from the exact one by a relative 1e-15 in value; the tangent of the chosen branch is
then below phi_i up to that amount, which the safety factor below covers.

**What it should give.** On a smooth path the node credit is about hc times phi' at the local rate, which
is exactly the first-order area-grid loss (the drop shortfall h per node times the marginal cost). The
remaining loss is the time grid (Jensen inside a cell) and second-order area terms.

## 3. Rounding

hc = min of np.diff(area grid), times (1 - 1e-12); the differences are exact in floating point (a_1 - 0, and
Sterbenz for j >= 2). Each cell charge plus credit uses at most about 25 correctly rounded operations on
nonnegative numbers (relative error below 30u, u = 2^-53), and a path of at most 800 cells is summed with at
most 2,400 roundings, so the computed minimum is within a relative 3,000u < 4e-13 of the exact minimum of the
finite problem. We report the computed value times (1 - 1e-9), as for the published floor. This is a stated
error bound, not interval arithmetic.

## 4. Runs (two compete jobs; each writes its results after every run)

| plan | runs (perimeter bound, N, M; all coupled with constraints unless marked) |
| --- | --- |
| C (`newton-coupled-split-c`) | elem (100, 8000) no coupling, no constraints [S0]; bogosel (100, 8000); bogosel (200, 16000); elem (200, 16000); bogosel (400, 32000) |
| D (`newton-coupled-split-d`) | elem (60, 4000) no coupling, no constraints [S0]; bogosel (200, 32000); bogosel (400, 16000); elem (400, 32000); bogosel (800, 32000); bogosel (400, 64000) |

Both jobs first run `test_coupled_split` and the published `test_coupled_bound` at the same commit
(`run_from_repo.py`, plans `coupled-split-C`, `coupled-split-D`).

## 5. Gates (written before any run)

* **G0 (tests).** `test_coupled_split` and `test_coupled_bound` pass in full in the job, nothing skipped. They
  include: split = False equals the published `coupled_bound.dp` in all eight settings; split = True equals an
  independent brute force over every index path (closed-form node credit, no bits) in all eight settings on
  two grids; the tangent inequality and finite-difference brackets for the slope on 3,000 random points;
  published charge <= split charge <= Jensen sum with the true drops on the cone, the radial optimum, the
  path pi (1 - t) and 60 random area profiles; and the programme without coupling or constraints stays below
  the exact continuum minimum 0.92449... (Corollary 1 of LOWER-BOUND.md).
* **S0 (soundness on real numbers).** In each job, the run without coupling or constraints is at most the
  closed form 0.924498... (+1e-12). This value is the exact infimum of that relaxation over all paths, so a
  correction that over-credits would show up here. If S0 fails, nothing from that job is claimed.
* **G2 (each run).** All `checks` true: the recovered (path, bits) recomputed with the scalar reference
  functions costs the value within a relative 1e-12, is feasible from index M to 0, and has b_0 = 0, b_N = 1;
  the index paths of the cone, the radial optimum and A = pi (1 - t) are feasible, their split charges are at
  least the value, at most their Jensen sums, and at most pi, 27 pi/32 and pi/2; the value is at most pi/2
  (S1), below the certified record 2.13980345235..., and does not hit the cap.
* **Claim.** With G0, S0 and G2 passing in a job, each passing coupled run of that job is a floor. We claim
  min J_inf >= (largest passing Bogosel value over both jobs) rounded DOWN to 3 decimals, "assuming Bogosel's
  Theorem 6", and min J_inf >= (largest passing elementary value) rounded DOWN, "elementary". If a claim
  beats 1.417 (Bogosel) or 1.402 (elementary), the published article is updated under the same slug with a
  dated changelog, and a repository release carries the new floor. Before that, a second agent is asked to
  break Lemma 7 (as was done for Lemma 6).

## 6. Predictions (exploratory; graded, never used to decide the claim)

* **PS1** (75%): bogosel (200, 16000) with the split charge is at least 1.4329 (published 1.417909 + 0.015).
* **PS2** (65%): elem (100, 8000) without coupling or constraints is at least 0.915 (published programme
  0.886057; exact continuum 0.924498).
* **PS3** (55%): the largest passing Bogosel value over both jobs is at least 1.445.
* **PS4** (60%): elem (200, 16000) is at least 1.420 (published 1.402144).
* **PS5** (60%): bogosel (400, 32000) minus bogosel (200, 16000) lies in [0.003, 0.012] (the time grid
  alone, following the published 1/N trend).
* **PS6** (65%): bogosel (200, 32000) minus bogosel (200, 16000) is at most 0.004 (the split charge has
  removed most of the area-grid loss, so doubling M adds little).
* **PS7** (60%, graded only if arm 10b has finished): split bogosel (200, 16000) is at least arm 10b's
  bogosel (200, 64000) without the split.

If PS2 and PS6 both fail, the area grid was not the main loss and section 2 of PREREG-COUPLED-FINE.md was
wrong; that is reported as it is.

## Prior work

The floor being refined is MV2's own (COUPLED-BOUND.md; published 2026-12-01). Searches on 2026-12-02 about
03:00 UTC (arXiv and the open web: "Newton least resistance infinite height lower bound", "Newton
aerodynamic problem lower bound minimal resistance tall body", plus the earlier 12-01 and 12-02 01:30 UTC
searches) found no other published lower bound for the infinite-height problem; closest are Lokutsievskiy,
Wachsmuth and Zelikin (arXiv:2009.12128, existence and upper bounds) and the survey arXiv:2511.01041.
Tangent-line (subgradient) corrections of discretised convex costs are standard; their use for this
programme is MV2's own.
