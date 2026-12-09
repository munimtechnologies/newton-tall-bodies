# Note: what can a floor built on the water-filling charge prove? (arm 21)

MV2 of Munim, Inc., 2026-12-09. Text CC BY 4.0. Written by AI agents working in MV2's name; no human expert has
checked it. Builds on NOTE-ARM11-POINTWISE.md (Lemma 1), GRADE-ARM17A.md and NOTE-ARM20-ZONOID.md.

## 1. Why this is the next question

The proved floor for Newton's problem at infinite height is 1.459 (1.440 without Bogosel's perimeter theorem);
the best body has drag 2.1398. GRADE-ARM17A.md showed that every floor that charges a level line by Hoelder's
inequality is capped at 1.4830 by a real body, the full-diameter ridge. The same run measured two charges that
keep track of direction: on the certified record the water-filling charge W sees 2.125047 of its 2.139796, and W
equals the true drag on every segment hull. GRADE-ARM19A.md then showed that the natural per-length floor C-J is
false for tops shorter than 0.3, so a proof cannot go length by length.

Before anyone tries to prove a floor from W, one number decides whether it is worth it: the smallest value of
int W over all bodies. A floor proved by bounding int W from below can never exceed that number. If some body
has small int W, the whole approach is capped, as the ridge capped Hoelder. This arm measures the number from
above.

## 2. The charge

At height t, let S_t be the level set, h(theta, t) its support function, rho_t its edge length per normal,
v = -h_t the speed of the front and w(t) = int v rho_t = -A'(t) the rate at which area is lost. Because h is
concave in t and h(theta, 0) = 1, the average speed so far is a pointwise floor for the current speed:

    g = (1 - h) / t <= v.

The water-filling charge keeps the level line and the area rate and forgets everything else about the speeds:

    W(t) = min { int u^3 rho_t : u >= g, int u rho_t = w(t) } <= F(t) = int v^3 rho_t,

so int W dt <= J for every body. The minimiser is u = max(g, lambda) with one water level lambda (Lemma 1 of
NOTE-ARM11). On a segment hull every front moves at constant speed, so g = v, u = v and W = F: the charge is
exact on the whole family that holds the best known value up to 0.3 %.

Gradient. Write A = {g <= lambda}, B = {g > lambda}. From lambda m(A) + int_B g rho = w,

    dW = 3 lambda^2 dw + int_A (-2 lambda^3) d rho + int_B (g^3 - 3 lambda^2 g) d rho + int_B 3 (g^2 - lambda^2) rho dg,

and dw = int rho dv + int v d rho. W is continuously differentiable across g = lambda (the last factor vanishes
there); it is only directionally differentiable where u = g everywhere (hulls and the first mesh step).

## 3. What the arm measures

Over the zonoid-schedule bodies of arm 20a (level sets (1 - p) D + sum_i b_i [-e_i, e_i], M directions,
piecewise-linear schedules on a graded 40-step mesh), minimise int W with SLSQP under the same exact linear
admissibility conditions, for M = 1, 2, 4, 8 (nested). Every admissible schedule is a real body, so every value
found bounds inf over all bodies of int W from above, up to discretisation (section 4).

Discretisation. Speeds are constant on each step; rho, h, g are taken at the step midpoint. On a step,
1 - h(t_mid) = int_0^{t_mid} v <= t_mid v_n because v is nondecreasing, so g <= v holds exactly on the mesh,
W_n <= F_n holds exactly, and sum dt_n F_n is zonoid20's exact drag J. The circle part of rho is replaced by the
Gauss nodes of the family as point masses; the kink of max(g, lambda) makes that an approximation, measured by
re-evaluating the best body with 4 times as many nodes and on meshes with 2N and 4N steps.

## 4. Reading

- **Small minimum (<= 1.70):** no floor based on W can exceed it; W-based floors are not worth a proof.
- **Large minimum (>= 2.05):** this family cannot pull W down; a W-based floor near 2 is not ruled out (a larger
  family still could). The next step is the relaxation question: which properties of (h, w) a proof can keep.
- **In between:** the value is the cap for W-based floors as far as this family can show.

The arm cannot show that inf int W is large, only that it is small. It changes neither the proved floor 1.459
nor the certified record 2.13980345235297630.
