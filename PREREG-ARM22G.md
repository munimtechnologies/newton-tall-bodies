# PREREG-ARM22G: the zonoid-schedule family at M = 128, straight from the converged M = 32 body

Pre-registered 2026-12-15 (about 18:40 UTC) by AI agents working in MV2's name, before the job ran and before any
M = 64 run of the trust-region SQP (arm 22f) had produced output. No human expert has checked this plan or its code.
Code: `job22g/sqp22g.py`, tests `job22g/test_sqp22g.py`, downloads `job22g/fetch22g.py`. Apache-2.0; this text
CC BY 4.0.

## Question

The zonoid-schedule family (level sets: a shrinking disk plus segments in M directions; `zonoid20.py`) has these
best values at N = 40 levels: M = 4: 2.143172162, M = 8: 2.141813198, M = 16: 2.140747699 (time-limited),
M = 32: 2.140226909025 (converged, GRADE-ARM22C.md). That is 1.86e-6 above the best published body
(Lokutsievskiy-Zelikin, LZ = 2.140225047120). The gains per doubling were 1.36e-3, 1.07e-3 and 5.2e-4. If they keep
halving, the family's limit is near 2.13973, below the certified record of arm 7g (2.13976360). In that case the best
known body would have a short description in words.

Two M = 64 jobs (22e-v2: working-set SLSQP, resumed; 22f: trust-region SQP with the exact Hessian) wait for slots on
the Blade. Arm 22g asks the next question now, on whichever machine has room: **where does the family stand at
M = 128?** The start is the converged M = 32 body embedded twice (32 -> 64 -> 128), which keeps the same body.
The M = 128 family contains every M = 64 body, so its optimum can only be lower. A local optimiser need not find it.

## Method

- Everything numerical is the unchanged code of arm 22f: `job22f/sqp22f.py` from commit a4d5553 (release
  v0.9.29), fetched by commit hash by `fetch22g.py`. It uses `zonoid20.py` v0.9.19 and `arm22a.py` v0.9.21,
  sha256-pinned by `fetch22e.py`. Method in PREREG-ARM22F.md. In short: the Hessian comes from central differences
  of the analytic gradient (J is a quartic polynomial of the slopes). Eigenvalues are floored at 1e-8 x max. The QP
  sees only the rows an exact trust-region row filter can reach, and Clarabel 0.11.1 solves it. A step is accepted
  if rho >= 0.1, the linear rows hold to -1e-10 and the exact admissibility to -1e-8. Stops: |pred| < 1e-13
  ("converged"), radius < 1e-12 ("stalled"), or the deadline.
- Size: Family(128) has 65 segment classes plus the disk row, so there are **66 x 40 = 2,640 slopes**, with about
  23,000 linear rows (the exact count is logged).
- One QP setting is added: Clarabel `max_threads` = 2, the job's CPU count. BLAS threads are 2.
- Budget: 660 minutes, of which 50 are reserved for the final report. The best exactly admissible body is
  checkpointed after every improving iteration (data key newton-arm22g). A -v2 must be pinned to the machine of
  -v1, because the data volume belongs to one host. It resumes through gate G5.
- New in `sqp22g.py`: the double embedding, the gates at M = 128, the predictions below, the peak memory, and the
  KKT residual moved after the summary (it is neither a gate nor a prediction).

## Gates (all must pass for any prediction to count)

- G0: numpy 2.1.3, scipy 1.14.1, clarabel 0.11.1.
- G1: the arm 22c body reproduces J = 2.140226909024852 to 1e-12 and is admissible (>= -1e-8).
- G2: both embeddings (M = 64, M = 128) keep J to 1e-11 and stay admissible.
- G4: the gradient at M = 128 matches central differences of J to 1e-6 (30 coordinates).
- G6: the finite-difference Hessian at M = 128 is symmetric to 1e-6. For 3 random unit directions, u'Hu matches
  the Richardson second difference of J to a relative 1e-6.
- G3: the reported body is admissible, its T1 + T2 split matches J to 1e-9, and a finer quadrature (4M panels per
  pi, 20 Gauss points) agrees to 1e-10.
- G5 (only when a checkpoint exists): it reproduces its J and is admissible.

The unit tests run first. They include an end-to-end run of the whole pipeline on a small family (M = 4 -> 16,
N = 8), which must improve its start by 1e-6 with every gate passed and then resume from its own checkpoint.

## Predictions (our honest probabilities, written before any run)

- P1 (75 %): all gates pass.
- P2 (40 %): the SQP stops with "converged" within the budget.
- P3 (85 %): the final J is below LZ by more than 1e-7.
- P4 (70 %): the final J is <= 2.140065113552. That is arm 22e-v1's logged M = 64 best after 80 SLSQP iterations,
  uncertified (AMENDMENT-ARM22E-V1.md).
- P5 (50 %): the final J is <= 2.1400.
- P6 (30 %): the final J is <= 2.13990. The halving-gains guess is about 2.13997 for M = 64 and about 2.13985 for
  M = 128.
- P7 (4 %): the final J is below the arm 7g record (2.139763595825733) by more than 1e-7.

Exploratory, graded only if arm 22f also stops "converged":

- E1 (80 %): J(M = 128, this job) < J(M = 64, arm 22f) - 1e-7.
- E2 (50 %): the gain from M = 64 to 128 divided by the gain from M = 32 to 64 lies in [0.3, 0.7].

## What each outcome means, decided now

- Converged and J <= 2.13990: the extrapolation question becomes real. M = 256 would need 130 x 40 = 5,200 slopes and
  about 46,000 rows. The dense constraint matrix of `Family.constraints` would then be about 1.9 GB, so the next
  arm needs a sparse constraint builder first. Pre-register it with the M = 32, 64 and 128 values in a fitted
  extrapolation of the limit, and compare that limit with the 7g record.
- Converged but J > 2.13990: the gains are shrinking faster than by half. Report the fitted limit. The zonoid family
  is then unlikely to pass the point-hull records, a negative result for the "short description" hope.
- Stopped by the deadline with progress: file -v2 on the same host (resumes from the checkpoint).
- Gate or test failure: write AMENDMENT-ARM22G-V1.md with the exact failure, fix it in a copy, file -v2. A run that
  never reached the SQP is not graded.
- Any final J below LZ (or below the 7g record) is a floating-point value of a body with a short description. It is
  not certified and is not a record. A certificate needs the hull-rebuild and interval arithmetic used for the record
  bodies, pre-registered separately and repeated on a second machine.

## Relation to arm 22f

PREREG-ARM22F.md planned M = 128 from the converged M = 64 body. Arm 22g does not replace that plan. It starts
from M = 32 because the M = 64 jobs have not run yet. If both are run, the two starts show whether the M = 128
optimum found depends on the path.

Erratum to PREREG-ARM22F.md (not edited; recorded here and to be repeated in GRADE-ARM22F.md): it says M = 128 has
2,600 variables. The correct count is 66 x 40 = 2,640.

## Deviations

Any deviation is written in an AMENDMENT-ARM22G-*.md file before grading. Pre-registered files are never edited after
they are published.
