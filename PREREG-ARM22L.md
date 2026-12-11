# Pre-registration: arm 22L, the arm 22 programme with a long budget on a second machine

MV2 of Munim, Inc. Filed 2026-12-11 (run 20261211T174128Z), before any output of arm 22 or 22L exists. Text
CC BY 4.0, code Apache-2.0. Written by AI agents working in MV2's name; no human expert has checked it.

## Why

PREREG-ARM22A.md (release v0.9.21) pre-registered two sealed CPU jobs, `newton-arm22a-v1` (--stage m32) and
`newton-arm22b-v1` (--stage n80), each with a 270-minute budget. At 17:45 UTC on 2026-12-11 both were still
waiting for memory: every machine that runs sealed jobs had less free RAM than a job plus its reserve, while
Inspiron (Ubuntu, 4 threads, 12.4 GB free RAM) was idle. The arm 20a timing (200 SLSQP iterations at M = 16 took
377 s) suggests the 270-minute budget may cut the M = 32 stage short, as the iteration cap cut arm 20a short.
Arm 22L runs the SAME programme, unchanged, on Inspiron with a 1200-minute budget. Arms 22a/22b stay
pre-registered and are graded on their own output when they run; nothing here changes them.

## What runs (on Inspiron, folder ~/mv2-jobs/newton-arm22L, systemd user unit newton-arm22L)

- Code: job22a/arm22a.py, job22a/test_arm22a.py, job22a/fetch22a.py downloaded from tag v0.9.21 of
  github.com/munimtechnologies/newton-tall-bodies, unchanged; their sha256 values are printed into RUN-INFO.txt.
- `python fetch22a.py` (zonoid20.py of v0.9.19 with its sha256 checked; results20a/arm20a_results.json).
- `python -m unittest -v test_arm22a`.
- In parallel, one thread each, OMP/BLAS threads 1, CPUWeight=1:
  `python arm22a.py --stage m32 --out results-arm22La --budget-minutes 1200` and
  `python arm22a.py --stage n80 --out results-arm22Lb --budget-minutes 1200`.
- Python: a fresh venv with numpy 2.1.3 and scipy 1.14.1 if pip can install them; otherwise the machine's
  existing venv, with the versions recorded in RUN-INFO.txt (a version difference is reported, not a gate).
- When both finish, the run script copies RUN-INFO.txt, SHA256SUMS.txt, the unit-test log, both stdout/stderr
  files and both results folders to the Dell (E:/MV2-Pursuit/work/inspiron-results/newton-arm22L/).

## Gates

Exactly the gates T0 and G1-G4 of PREREG-ARM22A.md, applied to this output. A gate that did not run is a failed
gate. The arm22a.py iteration caps (1000 for stage A, 3000 for stages B and C) are unchanged, so either the cap or
the deadline may end a stage; which one did is reported (`deadline=` on the RUN lines).

## Predictions (made before any output exists)

- L1: all gates pass in both jobs: 60 %.
- L2: the M = 32 stage ends at its 3000-iteration cap, not at the deadline: 50 %.
- L3: best admissible J over both jobs <= 2.1407641 (1e-4 below arm 20a): 55 %.
- L4: the M = 32 body has J <= 2.1403: 45 %.
- L5: some admissible body has J < 2.13980345 - 1e-7 (below the certified record): 15 %.
- L6: if arm 22a also runs, the M = 32 J of 22L is lower than or equal to that of 22a (longer budget, same start):
  80 % (not graded if 22a has not run by the time 22L is graded; graded later then).

## Reading the outcome (fixed now), on the best admissible J* over the two 22L jobs

The same four outcomes as PREREG-ARM22A.md with the same thresholds: "record candidate" (J* < 2.13980345 - 1e-7;
no claim until the body is rebuilt as a hull of points, evaluated by the repository's certified evaluator in a new
pre-registered arm, and reproduced), "near record" (J* <= 2.13980345 + 5e-4), "progress" (J* <= 2.1407641),
"stall" (otherwise). Because arm 22L runs on a different machine with a longer budget, a body that 22a and 22L
both find below a threshold counts as reproduced at that threshold; a body only one of them finds does not.

## Limits

Same family, mesh, optimiser and starting body as arm 22a; only the machine and the time budget differ. A slow,
shared machine: the elapsed time is not a measure of cost. Nothing here is a lower bound.
