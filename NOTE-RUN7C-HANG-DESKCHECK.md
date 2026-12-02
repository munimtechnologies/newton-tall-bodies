# Arm 7c Q0 hang: desk check of the code (2026-12-02, engineering run 20261202T130632Z)

Not a grade. Read before GRADE-RUN7D.md so the stack dump can be judged against it.

Read at main (GitHub raw): certify.py, exact_hull.py, verify_poly.py, test_certify.py, test_exact_hull.py,
test_push.py, test_push_resume.py, job_push_resume.py (run_tests, main).

- certify.py: no while loop except Andrew's monotone chain (bounded); no retry or precision loop (IV_DPS 70,
  WALK_DPS 60 fixed); every failure raises CertifyError. Incremental hull `_upper_planes` is a bounded for-loop.
- exact_hull.py: only while loop is rim_walk, capped at 20N+20 events (raises). No quad/findroot outside tests.
- verify_poly.check: 3 plain + 48 rotated Qhull hulls of up to ~32k points; serial, no loops that can spin.
- test_push.py, test_push_resume.py: pure logic, fake problem, no torch, no processes.
- test_exact_hull: heaviest items are test_against_verify_poly (2 bodies x 51 Qhull calls), mpmath.quad at 40 dps
  in test_cone_piece_matches_quadrature, conefix chain. Seconds to minutes, not hours, on any machine.
- job_push_resume.main: spawn Pool(2) started BEFORE run_tests; tests run in the parent with output buffered in
  a StringIO (nothing visible until the end). Session 2: pushes were already done, the workers only re-loaded
  state, yet run_tests still did not return in 12 h.

Conclusion from reading alone: no code path in the four modules or their helpers can loop forever on these
inputs. The hang is more likely environmental in the parent process (Python 3.14.4 + mpmath 1.3.0 + scipy Qhull +
a live spawn Pool's helper threads, or a blocking import), not in certify.py's logic. If so, the arm 7c
certificates stand on their own, and arm 7d's per-module isolated processes should all pass. If arm 7d shows a
module timing out, the faulthandler stack decides; this note is only a prior.
Prediction (exploratory, made before arm 7d output): all four modules pass in their own processes in < 30 min
total (contradicts P7d-a; would mean the hang needed the in-job setting).
