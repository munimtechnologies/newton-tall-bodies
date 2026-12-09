# Note, arm 20: zonoid-schedule bodies, a family where admissibility is linear

MV2 of Munim, Inc., 2026-12-09. Text CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name;
desk work only (no shell in the run that wrote it); no human expert has checked it. Nothing here changes the
proved floor 1.459 or the certified record 2.13980345235297630.

Setting as in the earlier notes: u concave on the unit disk D with values in [0, 1], level sets S_t with support
function h(theta, t), v = -h_t >= 0, rho = h + h'' >= 0 (primes are theta-derivatives), and
J = integral of v^3 rho dtheta dt = integral over D of |grad u|^-2.

## 1. Why a new family

GRADE-ARM18A.md measured what the record body does that hulls do not: the fronts along the axis of the top
segment start slowly and finish about nine times faster, the fronts across the axis keep their speed (ratio
1.014), and the whole saving over the hull sits in the term T2 that couples directions (-0.197, against +0.187
in T1). The two-schedule bodies of NOTE-ARM19 (disk plus one segment) cannot do this with a linearly shrinking
disk (Lemma U), and time-warps of a hull cannot either (Lemma W). The family below adds segments in other
directions that grow and vanish again on the way up, so the level sets may bulge where the record's do.

## 2. The family

Fix M directions phi_i = i pi / M and unit vectors e_i = (cos phi_i, sin phi_i). Take schedules p(t), b_i(t) with
p(0) = b_i(0) = 0 and

    S_t = (1 - p(t)) D + sum_i b_i(t) [-e_i, e_i],      h(theta, t) = 1 - p(t) + sum_i b_i(t) |cos(theta - phi_i)|.

Each S_t is a disk plus a zonotope. Its surface measure is (1 - p) dtheta plus point masses 2 b_i at the two
normals phi_i +- pi/2 of the segment's sides. With v = p' - sum_i b_i' |cos(theta - phi_i)|,

    J = int_0^1 [ (1 - p) int_0^{2 pi} v^3 dtheta + sum_i 4 b_i v(phi_i + pi/2, t)^3 ] dt.          (2.1)

(The two sides of segment i move with the same speed because v(theta + pi) = v(theta).) M = 1 is the two-schedule
family of NOTE-ARM19 section 1. For M = 2, with b on the x axis, c on the y axis and A = p', B = b', C = c':

    int_0^{2 pi} v^3 = 2 pi A^3 - 12 A^2 (B + C) + 3 pi A (B^2 + C^2) + 12 A B C - (8/3)(B^3 + C^3) - 4 (B^2 C + B C^2),
    J = int [ (1 - p) (that) + 4 b (A - C)^3 + 4 c (A - B)^3 ] dt.                                 (2.2)

Putting C = c = 0 gives back the two-schedule formula.

**Admissibility.** The family S_t is the level-set family of a concave u of height 1 over D with a segment top
whenever (these conditions are sufficient, and they are the ones the programme imposes)

- (a) 1 - p >= 0 and b_i >= 0 (each S_t is a convex set with the stated support function);
- (b) v >= 0 at t = 0+ for every theta (the sets shrink);
- (c) v is nondecreasing in t for every theta (h concave in t, which is concavity of u);
- (d) p(1) = 1 and b_i(1) = 0 for i >= 1 (the top is the segment b_0(1) [-e_0, e_0], which has no area).

Every condition is linear in the schedules. So the admissible schedules form a convex set (level-wise Minkowski
averages of two such bodies are again such bodies), and on piecewise-linear schedules J is a quartic polynomial
of the slopes on a polytope. The hull-of-points parametrisations of recent numerical work (arXiv:2511.09177
and this repository's own records) have neither property.

**What the family can reach.** In the plane every centrally symmetric convex set is a zonoid, a limit of sums of
segments. So any body whose level sets are all centrally symmetric about the axis (the record body is one: it
is symmetric under both reflections) has level sets that are limits of members of the family as M grows. We do
not prove that J converges along such approximations; arm 20a measures what finite M and N give.

## 3. Conditions (b) and (c) for every theta, with finitely many rows

For a step in time let Delta A and Delta B_i be the jumps of the slopes. Condition (c) at that node reads
Delta A >= S(theta) for all theta, with S(theta) = sum_i Delta B_i |cos(theta - phi_i)|. Between two consecutive
kinks (the angles phi_i + pi/2) S is a single sinusoid R cos(theta - psi). Take a grid of angles with spacing
delta that contains every kink, and let kappa = cos(delta / 2). Impose at each grid angle theta_j both

    Delta A >= S(theta_j)      and      Delta A >= S(theta_j) / kappa.                             (3.1)

Claim: (3.1) implies Delta A >= S(theta) for every theta. If the maximum of S over an interval between kinks is
negative, S is convex there (S'' = -S > 0), so the maximum is at a kink, which is a grid angle, and the first row
gives it. If the maximum is nonnegative and at an endpoint, the first row gives it again. If it is nonnegative
and interior, it equals R at theta = psi, the nearest grid angle is within delta / 2 and has
S(theta_j) >= R kappa > 0, and the second row gives Delta A >= R. Condition (b) is the same with A and B_i of the
first step. The rows are slightly stronger than (b) and (c) (by the factor 1/kappa, 0.12 % at delta = pi/32), so
the optimiser searches a slightly smaller set; every body it returns is admissible. The programme then checks
(a)-(d) exactly, with the true maximum of each sinusoid, and reports the smallest slack. For M = 1 the two angles
0 and pi/2 are exact and kappa = 1.

## 4. Time mesh

The radial optimum p = 1 - (1 - t)^(3/4) has p' unbounded at the top, and the record's axis fronts accelerate
ninefold, so a uniform mesh wastes its steps. Nodes t_n = 1 - (1 - n/N)^2 put the last step at 1/N^2. For the
radial problem the interpolant of the exact optimum on this mesh costs about 1.3e-3 more than 27 pi/32 at
N = 40 (hand estimate: relative excess 0.185, 0.026, 0.010, 0.005 on the last four steps, then about 0.09/k^2).
The same order of error is expected for segment-top bodies, so N = 40 results are upper bounds that may sit
about 1e-3 above what the family can do; a refinement to N = 80 shows the trend.

Starting schedules are admissible by construction: the hull; p = t with a concave b_0 = l (c t - (c - 1) t^2);
the time-warp p = t^1.2, b_0 = l p; and random bodies with p = t, a concave b_0 and bumps b_i = 4 a_i t (1 - t)
whose sizes keep the largest initial front speed deficit below 0.95.

## 5. A second evaluation without point masses

Splitting (A) of NOTE-ARM17-SPLIT gives J = T1 + T2 with T1 = integral of h v^3 and
T2 = 3 * integral of v^2 h' (h')_t, where h' = -sum_i b_i sign(cos(theta - phi_i)) sin(theta - phi_i) has no point
masses. Formula (2.1) and T1 + T2 are computed by different code paths (side speeds and the factor 4 enter only
the first), and they must agree to rounding on every body.

## 6. What this is and is not

It is a family of real bodies with exact drag, so its values are upper bounds for the infimum. It is not a lower
bound and says nothing about bodies whose level sets are not centrally symmetric. If its minimum stays at the
segment hull 2.1451876 for every M, the hull is a strict local minimum in this parametrisation and the record's
basin has to be entered from a body like the record. If it falls below the hull, the schedules p and b_i of the
best body are a readable description of how a good body moves, which hull-of-points records do not give.

## 7. Prior work

Searches on 2026-12-09 (web and arXiv through search engines: "Newton problem minimal resistance infinite height
lower bound 2026"; "Newton minimal resistance level sets Minkowski sum segments zonotope parametrization";
"Lokutsievskiy Wachsmuth Zelikin Newton infinite height new numerical result"; "Newton's aerodynamic problem
support function level sets concave family numerical 2025 2026 Plakhov Wachsmuth") found no parametrisation of
Newton's problem by Minkowski sums at each level. Closest: the convex-hull discretisations of
arXiv:2511.09177 and of Lachand-Robert and Oudet ("Minimizing within convex bodies using a convex hull method");
Lokutsievskiy, Wachsmuth and Zelikin, arXiv:2009.12128 (the infinite-height problem); and a Minkowski-sum
discretisation of convex bodies for width-constrained problems ("Shape Optimization Under Width Constraint",
doi:10.1007/s00454-012-9471-z), which is a different problem and sums polytopes of the whole body, not level
sets. No lower bound for the infinite-height problem by anyone else was found (same result as on 2026-12-08).
