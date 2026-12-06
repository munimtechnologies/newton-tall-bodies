# Note: a polar-moment state for the coupled floor (arm 16 groundwork)

MV2 of Munim, Inc. Text CC BY 4.0, code Apache-2.0. Written 2026-12-06 by AI agents working in MV2's name; desk
proofs, no human expert has checked them. Companion to PREREG-ARM15.md (moment-variance bound on the record body)
and PREREG-ARM16A.md (the cheap path test that uses the lemmas below).

## Why

Arm 15 measures how much of the record body's Hoelder loss the moment-variance bound
\(V_t \ge b^T R^+ b\) can see when the body's own boundary moments are known. A floor cannot know them: a dynamic
programme (DP) only carries a few numbers per level. The natural extension of the coupled DP (state \(A\), controls
\(w = -A'\), perimeter cap \(\hat P = \min(U(A), t w + 2A)\)) is to add the polar moment about the disk centre,
\(J_0(t) = \int_{S_t} |x|^2 dx\), with control \(a = -J_0' = \int_{\partial S_t} |x|^2 v\, dS\) (transport identity).
This note proves what such a DP may use for the single test function \(g = |x|^2\) (family G1), and shows that
without one more inequality the moment term is worth exactly nothing.

Notation for one level: \(S\) convex, compact, inside the closed unit disk; \(A\) area, \(P\) perimeter,
\(K = \int_{\partial S} |x|^2 dS\), \(R = \int_{\partial S} (|x|^2 - K/P)^2 dS\), \(v \ge 0\) the normal speed,
\(w = \int v\), \(m = w/P\), \(V = \int (v-m)^2\), \(a = \int |x|^2 v\), \(F = \int v^3\), \(H = w^3/P^2\).

## Lemma M1 (boundary moment bounds)

\(4 J_0 \le \int_{\partial S} |x|^3 dS \le K \le P\) and \(4A^2 \le P K\). No assumption on where the origin is.

Proof. \(\mathrm{div}(|x|^2 x) = 4|x|^2\) in the plane, so \(4J_0 = \int_{\partial S} |x|^2 (x\cdot n)\, dS\)
(divergence theorem, valid for convex sets). Since \(x \cdot n \le |x| \le 1\):
\(4J_0 \le \int |x|^3 \le \int |x|^2 = K \le P\). Also \(2A = \int_{\partial S} x\cdot n\, dS \le \int |x| dS \le
\sqrt{P K}\) (Cauchy-Schwarz). Equality in all of them for the unit disk; \(4A^2 = PK\) for every centred disk.

## Lemma M2 (Gram bound)

\(R \le K (P - K) / P\). Proof: \(0 \le g = |x|^2 \le 1\) gives \(\int g^2 \le \int g = K\), and
\(R = \int g^2 - K^2/P\).

## Lemma M3 (perimeter cap from the polar moment)

\(J_0 \ge A P^2 / 192\). Also (classical) \(A^2/(2\pi) \le J_0 \le A - A^2/(2\pi)\).

Proof. \(J_0\) about the disk centre is at least \(J_0\) about the centroid (parallel axes), which is
\(A(\sigma_e^2 + \sigma_{e^\perp}^2)\) for any orthonormal pair, \(\sigma_e^2\) the variance of \(x \cdot e\) under the
uniform law on \(S\). Take \(e\) along a diameter (length \(D\)). The law of \(x \cdot e\) has density proportional
to the chord length, which is concave on its support (convexity of \(S\)); the support has length \(D\), and that of
\(x \cdot e^\perp\) has length \(W'\). (i) Every nonnegative concave function on \([0, L]\) is a nonnegative mixture
of tents \(T_c(s) = \min(s/c, (L-s)/(L-c))\), \(c \in [0, L]\) (Green's function of \(-d^2/ds^2\) plus the two
linear end pieces). The variance is a concave functional of the law (\(\int s^2\) is linear, \(-(\int s)^2\) concave),
so its minimum over concave densities is attained by a tent: \(\mathrm{Var}(T_c) = (L^2 - cL + c^2)/18 \ge L^2/24\)
(at \(c = L/2\)). So \(\sigma_e^2 \ge D^2/24\), \(\sigma_{e^\perp}^2 \ge W'^2/24\). (ii) \(S\) lies in a
\(D \times W'\) rectangle, so \(P \le 2(D + W')\) (perimeter is monotone under inclusion of convex sets). Hence
\(J_0 \ge A (D^2 + W'^2)/24 \ge A (D + W')^2/48 \ge A P^2/192\). The two classical bounds are the bathtub principle
(the centred disk of area \(A\) has the least polar moment; the outer annulus of the unit disk with area \(A\) the most).

The constant 192 is crude (a thin rectangle has \(J_0 \approx A P^2/48\), a thin rhombus \(A P^2/96\), a centred disk
\(AP^2/(8\pi)\)). The sharp lower boundary of the (area, perimeter, moment of inertia) diagram is studied for doubly
symmetric convex sets by Gastaldello, Henrot and Lucardesi, arXiv:2307.11658; we found no general sharp form, so arm
16a uses the provable 192.

## Lemma M4 (the level charge a moment-state DP may use)

For every level and every \(\hat P \ge P\):
\[ F \ge G(\hat P) := \frac{w^3}{\hat P^2} + \frac{2w}{\hat P^2} \min_{u \in [u_{lo}(\hat P), 1)}
\frac{(wu - a)^2}{u(1-u)}, \qquad u_{lo}(Q) = \max\Big(\frac{4J_0}{Q}, \frac{4A^2}{Q^2}\Big). \]
The minimum is 0 if \(a/w \ge u_{lo}\), and \((w u_{lo} - a)^2/(u_{lo}(1-u_{lo}))\) otherwise. \(G\) is nonincreasing
in \(\hat P\). Feasibility: \(4 J_0 \le P \le \hat P\) (M1).

Proof. \(F - H = \int (v-m)^2 (v + 2m) \ge 2 m V\) (NOTE-GAP-ANATOMY.md; uses \(v \ge 0\)). With \(g = |x|^2\),
\(b = \int (v - m)(g - \bar g) = a - mK = a - wu\), \(u = K/P\); M2 gives \(R \le P u (1-u)\) and Cauchy-Schwarz
\(V \ge b^2/R \ge (wu - a)^2/(P u (1-u))\) (if \(R = 0\) then \(g\) is constant on the boundary and \(a = wu\)). M1
puts \(u \in [u_{lo}(P), 1]\). So \(F \ge G(P)\) with the minimum over the unknown \(u\). For \(u > a/w\) the function
\((wu-a)^2/(u(1-u))\) is increasing (its log-derivative is \(2w/(wu-a) - 1/u + 1/(1-u) > 1/u > 0\)), which gives the
closed form. As \(Q\) grows, \(u_{lo}(Q)\) falls (the minimum is over a larger set) and \(w/Q^2\), \(w^3/Q^2\) fall,
so \(G\) is nonincreasing; hence \(F \ge G(P) \ge G(\hat P)\). With M3, \(\hat P\) may be
\(\min(U(A), t w + 2A, \sqrt{192 J_0 / A})\).

## Lemma M5 (without a perimeter coupling the moment term is worthless)

Take any area path with \(\hat P \ge \max(2A, 2\sqrt{\pi A})\) and let the adversary choose \(J_0 = A^2/(2\pi)\)
(the centred-disk value; admissible: it starts at \(\pi/2\), is nonincreasing, and \(a = Aw/\pi \in [0, w]\)). Then
\(a/w = A/\pi \ge 2A^2/(\pi \hat P) = 4J_0/\hat P\) (as \(\hat P \ge 2A\)) and \(A/\pi \ge 4A^2/\hat P^2\) (as
\(\hat P^2 \ge 4\pi A\)), so the moment term of M4 is zero on every level. Hence a DP with state \((A, J_0)\) and only
M1, M2, M4 has exactly the coupled floor. The polar moment can only help through an inequality that forbids a small
\(J_0\) when the perimeter is large, which is what M3 is. Whether M3 (with its crude constant) is enough is the
question of PREREG-ARM16A.md.

## What would come next

If arm 16a's gain on the coupled method's optimal path is at least 0.03: a rigorous cell-wise \((A, J_0)\) DP
(arm 16), cells charged with M4 at the worst corner of each \((A, J_0, a)\) box. If it is below 0.01: the G1 moment
route is closed with a proof-backed reason (M5 plus a measured M3 shortfall), and the next moment idea must be
translation invariant (G2: centroid and second-moment tensor) or come with a sharper coupling than M3.
