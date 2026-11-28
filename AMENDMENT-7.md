# Amendment 7: arm 8, a rigorous interval enclosure of J_inf for the record bodies

Written 2026-11-28 at about 21:15 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: Apache-2.0 (code), CC BY 4.0 (text).

**Timing, stated plainly.** We wrote this file and `certify.py` before arm 6b (AMENDMENT-6.md) had
returned and before any output of arm 7 existed. We have read arm 6's output (GRADE-RUN6.md). That
includes each body's largest Qhull support violation, which the predictions below use. None of the
arm-8 code has run when this file is committed.

## Why

Every value so far, including arm 6's 60/90-digit exact-rim values, is a floating-point
*computation*, not a *proof*. Arm 6 also shows that its evaluator accepted Qhull triangulations in
which a point sits up to 6.7e-17 above a facet (`max_support_violation` for lz-free-s0 and
lz-free-s1). In those bodies, the surface it integrated is not exactly the convex hull, even though
the error is far too small to matter for the comparison with LZ. Arm 8 replaces this with an
enclosure [lo, hi] that provably contains J_inf of exactly the body defined by the stored floats.

## The method (`certify.py`)

An incremental 3-D convex hull in exact integer arithmetic and exact_hull's 60-digit rim walk are
used only to **propose** the structure. Each proposal is then **verified**, so a bug in a proposer
can only cause a refusal, never a wrong enclosure:

1. **Flat faces (exact integers).** All coordinates are exact binary floats, so they are integers
   over one power of two. Every proposed face plane must support all points exactly; planes that
   fail are dropped. Faces are merged by exact plane. Each face is conv(points exactly on its
   plane), and its area is exact. (The record bodies contain mirror images of on-axis points whose
   y-coordinates are rounding residues near 1e-17, so their hulls have sliver faces. Floating-point
   hulls such as Qhull cannot be trusted there. That is why the proposer is exact too.)
   **Completeness is proved exactly:** the face areas
   must add up to the area of the 2-D convex hull of all projected points. A face whose plane
   exactly touches the rim (margin 0) is refused. The flat-face part of J_inf is an exact rational.
2. **Rim (interval arithmetic, mpmath.iv at 70 digits).** Each proposed hand-over angle t*
   (apex i to apex j) is enclosed in an interval of half-width 1e-45. On it,
   f_ij(t) = z_j - z_i - (z_j p_i - z_i p_j).b(t) goes from negative to positive and f_ij' > 0, so
   t* is the unique root there. The enclosures must increase strictly around the circle. On every
   arc we prove s_j <= s_apex for every other point j. Either it holds exactly on the whole circle
   (z_j - z_i <= -|v|, checked in exact rationals), or the arc is cut into sub-arcs shorter than
   1 rad, each with f_ij <= 0 at both ends and (f_ij' < 0 at the start or f_ij' > 0 at the end). A
   sinusoid on an arc shorter than pi with those signs has no maximum inside, so it is <= 0
   throughout.
3. **Values (intervals).** The T2 triangles and the cone integrals are evaluated over the angle
   enclosures. The cone antiderivative is written with sin and cos only:
   F(t) = t - 3W + 3(r^2 t/2 + wW/2) - (r^2 W - W^3/3), with w = x cos t + y sin t,
   W = x sin t - y cos t and F' = (1 - w)^3. The bounds are rounded outward to 45 decimals from the
   exact interval endpoints.

**Why these pieces give J_inf exactly.** Every point of the upper surface lies on a supporting
plane of the body K. A non-vertical supporting plane of K is determined by its gradient, so pieces
on different supporting planes have projected regions with disjoint interiors. A supporting plane
z = alpha + g.x touches the rim circle iff alpha = |g|, and then at exactly one rim point. Planes
with alpha > |g| touch K in conv(P on the plane): these are the upper-hull faces of P with positive
margin (step 1). Planes with alpha = |g| are the rim tangent planes. At angle t, the tangent plane
has slope max_k s_k(t), and it touches K in the segment from b(t) to the maximising point (a cone
ruling), or in a triangle at the finitely many angles where two points tie (step 2). Every point of
the disk therefore lies in exactly one piece, up to edges and vertices (measure zero). The sum in
step 3 is J_inf. The remaining assumptions are the correctness of Python integers/Fractions and of
mpmath's interval sin, cos and arithmetic. No human has checked this argument.

## Pre-registered rules (arm 8, `job_certify.py`)

The inputs are the five bodies of arm 6, read from the repository: lz-free-s0 and lz-free-s1
(arm 2), jinf-k2-s2, jinf-k2-s0 and jinf-k1-s0 (arm 1), each built with `exact_hull.dihedral_images`
from `best_params` exactly as in arm 6.

* **K0 (tests).** `test_certify.py` passes in full, nothing skipped. Its tests cover closed forms
  (single cone, screwdriver), exactly coplanar and nearly coplanar faces, random bodies against
  exact_hull, hidden points, and four deliberately wrong proposals (a missing rim piece, a shifted
  event, a dropped facet, no facets) that must be refused.
* **K1 (certified record, arm 2).** K0 passes; certify(lz-free-s0) returns without error; every
  height <= 1 and every radius < 1 (exact); and hi <= 2.140225047120 - 1e-6. If K1 passes, we
  call the record "rigorously certified (interval arithmetic, Amendment 7)": J_inf(lz-free-s0) is
  proved to lie below the best published value. This is still an upper bound on the optimum, not
  an optimality claim.
* **K2 (arm 1's best).** The same for jinf-k2-s2.
* If certify raises for a body, the error is reported verbatim and the body keeps its
  arm-6 status. Nothing is withdrawn on that basis alone.

## Predictions (pre-registered, exploratory; no bearing on K0-K2)

* **P8a.** All five bodies certify.
* **P8b.** Every enclosure is narrower than 1e-35.
* **P8c.** For lz-free-s0 and lz-free-s1, where arm 6 accepted support violations of about
  7e-17, the arm-6 90-digit value lies **outside** the enclosure: 1e-25 < |arm-6 value - midpoint|
  < 1e-13. This means arm 6's value was off at about the 1e-16 level, not at its claimed 90 digits.
* **P8d.** For the three arm-1 bodies, where arm 6's largest violation was 2.5e-91 (rounding of
  exactly coplanar points), |arm-6 value - midpoint| <= 1e-40.

## Run

On Inspiron: `inspiron/run8.sh <commit>` checks that the `w-cert` worktree is at the commit that
contains this file, with no tracked changes. It then runs `job_certify.py --root <worktree>` in
venv-torch with one thread, as the systemd user unit newton-run8 (timeout 180 minutes), into
`results8/` (`DONE8.txt` when finished). The same job may also run in a sealed container on another
machine as a reproducibility check (`--root` omitted: it downloads the same files and records their
sha256). If both run, both results are reported. K0-K2 are graded on the Inspiron run, or on
whichever finishes first if the other never does.

## Addendum (2026-11-28, about 22:50 UTC): an mpmath-version bug fixed before any run

Written before any arm-8 code had run anywhere. Inspiron, where arm 8 was to run, had not answered
since about 21:30 UTC, and the sealed-container copy had not returned. No arm-8 output exists, so
none was seen.

**The bug.** `certainly_pos(x)` and `certainly_neg(x)` were written as `(x > 0) is True` and
`(x < 0) is True`. That relies on mpmath 1.3.0, whose interval comparisons return `None` when the
answer is undecided (`libmpi.mpi_lt` ends with `return None`). In mpmath 1.4.0 and 1.4.1, the
current releases, the same function ends with `raise ValueError`. Under 1.4.x the existing test
`certainly_neg(iv.mpf((-1, 0)))` would therefore error, so K0 would fail. Every undecided sign check
in `certify` would also raise ValueError instead of returning False. We found this by reading both
versions of mpmath's source, not by running anything. The bug can only stop a run. It can never
widen or move an enclosure.

**The fix.** Both helpers now decide from the exact interval endpoints: `certainly_pos(x)` is
`lo_frac(x) > 0` and `certainly_neg(x)` is `hi_frac(x) < 0`, compared as exact Fractions. Under
mpmath 1.3.0 this returns the same value as before for every interval (there, `x > 0` is True
exactly when the lower endpoint is > 0), so a run with 1.3.0 on either version of the code gives the
same result. `certify` now also reports `mpmath_version`.

**Test added to K0.** `test_no_interval_ordering_needed` passes the helpers an interval stand-in
that raises on every ordering comparison. It checks that they still decide correctly, including at
endpoints equal to 0. K0 now means the suite with this test, in full and nothing skipped.

**Nothing else changes.** The pass rules K0-K2, the predictions P8a-P8d, the inputs, `job_certify.py`
and `inspiron/run8.sh` are unchanged. The sealed-container job `newton-certify-v1` pins mpmath
1.3.0, so it is valid with either version. If both runs return, both are reported, as stated above.
