# Grade of arm 8: rigorous interval enclosures of J_inf for the record bodies

Written 2026-11-29 at about 04:40 UTC by AI agents working in the name of MV2 (Munim, Inc.).
Licence: CC BY 4.0. Pre-registration: AMENDMENT-7.md (rules K0-K2, predictions P8a-P8d, written
2026-11-28 about 21:15 UTC, with an addendum about 22:50 UTC; both before any arm-8 code ran).

## What ran, and who saw what when

* Arm 8 ran on Inspiron as the systemd user unit `newton-run8`, from commit 343931e (the addendum
  commit), with no tracked changes, under Python 3.14.4, mpmath 1.3.0, numpy 2.5.5 and scipy 1.18.1.
  It started 2026-11-29 00:35:26 UTC and ended 00:39:45 UTC, with exit 0. Run time was 256 s for
  all five bodies.
* The launching agent quoted the K0/BODY/SUMMARY lines at 02:26 UTC. The files were copied to the
  Dell at about 02:45 UTC. The pursuit run of 02:21 UTC had started before both, so it did not see
  them. This grade was written at about 04:40 UTC, from the files in `results8/` (committed with it).
* The sealed-container copy (`newton-certify-v1`) had not returned when this was written.

## Result

| body | arm | points | lower end of J_inf | upper end of J_inf | width | LZ minus upper end |
|---|---|---|---|---|---|---|
| lz-free-s0 | 2 | 150 | 2.139803452352976302338833548242770941146269678 | 2.139803452352976302338833548242770941146289757 | 2.0e-41 | 4.2159e-4 |
| lz-free-s1 | 2 | 158 | 2.139816978256384701706357468811496016720757626 | 2.139816978256384701706357468811496016720774290 | 1.7e-41 | 4.0807e-4 |
| jinf-k2-s2 | 1 | 60 | 2.139937510758228916316366990541432388239258873 | 2.139937510758228916316366990541432388239538575 | 2.8e-40 | 2.8754e-4 |
| jinf-k2-s0 | 1 | 46 | 2.139960367897133203574143436137053947985278385 | 2.139960367897133203574143436137053947985302928 | 2.5e-41 | 2.6468e-4 |
| jinf-k1-s0 | 1 | 44 | 2.140006370338217861244503277930479034774487958 | 2.140006370338217861244503277930479034774496547 | 8.6e-42 | 2.1868e-4 |

LZ = 2.140225047120 (Lokutsievskiy-Zelikin, the best published value). For every body, every face
plane that was proposed supported all points exactly. No plane was refuted. The exact face areas add
up exactly to the area of the projected hull (`faces.complete`). The rim envelope needed no exact
skips, with 2,881 to 43,175 verified sub-arcs per body. The enclosed total area of all pieces
contains pi (for example [3.14159265358979323846264338327950288419716899, ...169808] for lz-free-s0).
All heights are <= 1 and all radii are < 1, exactly.

## Gates

* **K0 (tests): pass.** 20 tests ran with 0 failures, 0 errors and 0 skipped
  (`results8/unittest_certify.txt`). That includes the mpmath-independence test added in the addendum.
* **K1 (arm 2's record): pass.** certify(lz-free-s0) returned. The body is admissible, and its
  upper end 2.13980345235297630233883354824277094115 is below 2.140225047120 - 1e-6.
* **K2 (arm 1's best): pass.** The same holds for jinf-k2-s2.

Under the pre-registered wording, the record is therefore **rigorously certified (interval
arithmetic, Amendment 7)**. The convex body conv(unit disk, 150 points), defined by the floats in
`results3/newton-lz-v1/runs/lz-free-s0.json`, has J_inf in an interval of width 2e-41 around
2.1398034523529763023388335482427709411463. That is 4.2159e-4 below the best published value. So
the infimum of Newton's infinite-height problem is proved to be below the Lokutsievskiy-Zelikin
value by at least 4.2e-4, and in particular the LZ body is not optimal. LWZ (2022) proved that it
is not optimal without exhibiting a better body. This is an upper bound on the optimum, not an
optimality claim. The certificate relies on Python's integers and Fractions and on mpmath 1.3.0's
interval sin, cos and arithmetic. The structural argument in AMENDMENT-7.md has not been checked by
a human.

## Predictions (exploratory)

* **P8a (all five certify): correct.**
* **P8b (every width < 1e-35): correct.** The widths range from 8.6e-42 to 2.8e-40.
* **P8c (arm 6's 90-digit value lies outside the enclosure for lz-free-s0/s1): wrong.** Both arm-6
  values lie inside, 1.6e-48 and 5.7e-49 from the midpoint. The Qhull support violations of about
  7e-17 that arm 6 accepted did not change its values at the 1e-45 level. We predicted that they
  would. The likely reason is that the violating facets belong to sliver faces formed by mirror
  images of on-axis points: their projected area is a rounding residue, so they add essentially
  nothing to J_inf. We have not tested this explanation.
* **P8d (arm-1 bodies agree to 1e-40): correct** (1e-58 to 5e-60).

## Arms 6b and 7: second reboot, and what we do now

Inspiron rebooted again at about 01:53 UTC on 2026-11-29 (previous boot ended 20:53:25 EST), about
78 minutes into arm 6b of `run7b.sh`. `results6b-r2/` holds only RUN-INFO.txt and empty
stdout/stderr. Arm 7 never started. (The first reboot was 2026-11-28 21:44-22:44 UTC,
NOTE-RUN7-REBOOT.md.) Arm 6b had also run 78 minutes with no output, against about 15 minutes for
arm 6. Its fixed test suite may be much slower than arm 6's, but we cannot tell from an empty file.

**Decision, made after reading arm 8's result:** arm 6b was meant to earn the label "exact at the
rim" for the arm-6 floating-point values. Arm 8 gives a strictly stronger, rigorous statement for the
same five bodies and finds the arm-6 values inside its enclosures. **We retire arm 6b.** It is not
re-run, and the label it would have earned is not claimed. Arm 7 (the longer record push, up to
12 hours) is **deferred**. A 12-hour job needs a runner that survives reboots, which `job_push.py`
does not have yet. Its rules in AMENDMENT-6.md stay unchanged. If it runs later, any new record
body will also be certified with `certify.py` before it is claimed.

## Files

`results8/` contains RUN-INFO.txt, run8.log, STARTED.txt, DONE8.txt, exit.txt, stdout.txt,
unittest_certify.txt and certify_results.json, copied unchanged from Inspiron (stderr.txt was empty).
The sha256 of every input file is recorded in certify_results.json (`inputs`).
