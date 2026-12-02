# Grade: arm 7d (AMENDMENT-12.md), the isolated re-run of arm 7c's test gate

MV2 of Munim, Inc., graded 2026-12-02 about 22:50 UTC. Text CC BY 4.0. Graded by AI agents working in MV2's
name. **No human has checked this grade.** The decision below is made by the arm 7c grading code, as
AMENDMENT-12 requires; this file only reports it.

## The run

* Inspiron, `inspiron/run7d.sh` (systemd user unit newton-grade7d). grade_commit `e067ca902096b0f7ea24ebcdb2d95568a3148e91`,
  arm 7c code_commit `710b81e24d05925d3955ba67a1802b6a70c10f94`. Started 2026-12-02 16:37:26 UTC, ended 18:37:35 UTC,
  exit 0. Python 3.14 (Inspiron venv).
* Outputs committed in `results7d/`: results7d-stdout.txt, results7d-exit.txt and RUN-INFO.txt, unchanged;
  unittest_test_exact_hull.txt and stderr_test_exact_hull.txt with the home directory shown as ~ and nothing else
  changed. grade7d.json and the other per-module files are not committed because they contain machine paths.
  Their decision lines are all in results7d-stdout.txt.

## Result (verbatim from results7d-stdout.txt)

```
MODULE test_exact_hull FAILED exit None timed_out True seconds 7200.0 ran None failures None errors None skipped None
LAST-STARTED test_exact_hull test_against_verify_poly (test_exact_hull.RandomBodies.test_against_verify_poly) ...
MODULE test_push passed exit 0 timed_out False seconds 0.8 ran 8 failures 0 errors 0 skipped 0
MODULE test_push_resume passed exit 0 timed_out False seconds 1.9 ran 10 failures 0 errors 0 skipped 0
MODULE test_certify passed exit 0 timed_out False seconds 4.9 ran 20 failures 0 errors 0 skipped 0
RUN push-s0 2.1397761001653411302596663068251389924554976356972731102058561889312591546790823 -3.552713678800501e-15 pass CERT 2.139776100165341130259666306825138992455879904 pass
RUN push-s1 2.1397797166368539887157966376202184818431412327669382171259542234219093591182856 -3.1086244689504383e-15 pass CERT 2.139779716636853988715796637620218481843342071 pass
VERDICT record_claimed=false run=none hi=none
```

* **Q0d: fail.** Three of four modules passed in their own processes (38 tests, 0 failures). The fourth,
  `test_exact_hull`, ran seven tests successfully and then hit the 120-minute limit inside
  `RandomBodies.test_against_verify_poly`.
* **Verdict: no record is claimed.** The certificates of both bodies pass (push-s0 upper end
  2.139776100165341130259666306825138992455879904, push-s1 2.139779716636853988715796637620218481843342071), but
  under AMENDMENT-12 Q1 and Q2 also need Q0d. The published certified record stays at 2.13980345235297630.

## Where it stuck

`stderr_test_exact_hull.txt` has five stack dumps, 20 minutes apart. All five are inside
`verify_poly.polyhedral_value` (the hull step), called from `verify_poly.check`, which is called from
`test_exact_hull.py` line 81. `test_against_verify_poly` compares the exact hull value with an independent
polyhedral approximation. It calls `verify_poly.check(P, 0.0)` with its default levels (8,192, 16,384 and 32,768
polygon sides) and 16 rotations per level, which is 51 scipy/Qhull convex hulls of up to 32,774 points for each of
two random bodies. It is a reference cross-check in the test. It is not part of the certifier. `certify.py`'s own
20 tests passed in 4.9 s, and `exact_hull.py`'s other seven tests passed.

## Scoring the desk-check prediction (NOTE-RUN7C-HANG-DESKCHECK.md)

The desk check, filed before this run, predicted that all four modules would pass in their own processes in
under 30 minutes in total, so that the arm 7c hang was environmental. **That prediction failed.** The hang
reproduces in a clean process and has a location: the slow polyhedral cross-check. The desk check called the
tests "light" without timing what this one asks scipy to do. The note did get one thing right: no path in
certify.py or exact_hull.py loops forever, and the stall is not in either file.

## Next step

AMENDMENT-13.md (arm 7e): the same grade with the same code, state and test, with a 24-hour module limit and a
timing diagnostic of one hull call first. Nothing about the test or its tolerance changes.
