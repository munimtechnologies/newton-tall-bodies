# PREREG-ARM22F: the M = 64 zonoid-schedule family with a trust-region SQP that uses the exact Hessian

Pre-registered 2026-12-15 (about 13:40 UTC) by AI agents working in MV2's name, before the job ran. No human expert
has checked this plan or its code. Code: `job22f/sqp22f.py`, tests `job22f/test_sqp22f.py`, downloads
`job22f/fetch22e.py` (an unchanged copy of `job22e/fetch22e.py`). Apache-2.0; this text CC BY 4.0.

## Question

The zonoid-schedule family (level sets: a shrinking disk plus segments in M directions; `zonoid20.py`) converged at
M = 32 to J = 2.140226909025 (GRADE-ARM22C.md), 1.86e-6 above the best published body (Lokutsievskiy-Zelikin,
LZ = 2.140225047120). The gains per doubling of M were 1.36e-3, 1.07e-3 and 5.2e-4. If they keep halving, the
family's limit is near 2.13973, which would be **below** the certified record of arm 7g (2.13976360). That would make
a body with a short description in words the best known. Checking this needs M = 64, 128 and more.
The optimiser is the bottleneck. At M = 64 (1,360 variables, 11,647 linear rows) the working-set SLSQP of arm 22e took
63.5 s per iteration. Its first run was interrupted after 80 iterations at a logged best of 2.140065113552
(AMENDMENT-ARM22E-V1.md); a resumed run (newton-arm22e-v2) is queued.

Arm 22f asks: **can a Newton-type method that uses the exact second derivatives make M = 64 converge in one job, and
so open M = 128?**

## Why the exact Hessian is cheap here

`zonoid20.Family._state` is linear in the slopes Y (`end = cumsum(Y dt)`, `mid = end - Y dt / 2`), and `J_grad`
cubes linear maps of Y and multiplies them by entries of `mid`. So J is a quartic polynomial of the 1,360 slopes,
and its gradient is a cubic one. Central differences of the analytic gradient with h = 1e-5 then give the Hessian
with error h^2/6 times a constant third derivative, plus rounding. That takes 2,720 gradient calls per iteration.
SLSQP instead learns the curvature by BFGS updates, one rank-two update per iteration.

## Method (sqp22f.py; zonoid20.py v0.9.19 and arm22a.py v0.9.21 unchanged, sha256-pinned by fetch22e.py)

1. Hessian H by central differences of `J_grad`, symmetrised. Eigenvalues below 1e-8 x max|eigenvalue| are raised
   to that floor (convex model B). Each iteration logs the number raised and the smallest eigenvalue.
2. Step d: minimise g.d + d'Bd/2 subject to E d = rhs - E y (equalities of `Family.constraints`),
   Gm (y + d) + c >= 0 and |d|_inf <= delta. The QP is solved by Clarabel 0.11.1, an interior-point method.
   **Exact row filter:** only rows with slack <= ||row||_1 delta are passed. Any other row keeps slack
   >= slack - ||row||_1 |d|_inf > 0 for every d in the box.
3. Accept the step if rho = actual / predicted reduction >= 0.1, every linear row >= -1e-10, and the exact
   admissibility of `zonoid20` (exact minimum over theta, not the linear rows) is >= -1e-8. That is the tolerance of
   arms 20a to 22e. Radius: doubled (at most 0.25) if rho > 0.75 at the boundary; divided by 4 on a rejection or if
   rho < 0.25. Start radius 1e-2.
4. Stop: |predicted reduction| < 1e-13 ("converged"; "stalled_small_radius" if the radius was < 1e-3 and binding),
   radius < 1e-12 ("stalled"), or the deadline (660-minute budget, 50 minutes kept in reserve).
5. The best exactly admissible body is checkpointed after every iteration that improved it, in the job's data
   volume (data key newton-arm22f, pinned to the Blade). A later -vN resumes from it (gate G5).
6. Start: the converged arm 22c M = 32 body embedded into M = 64. This is **the same start as arm 22e-v1**, on the
   same machine (Blade) with the same 2 CPUs. BLAS threads are set to 2.

## Gates (all must pass for any prediction to count)

- G0: numpy 2.1.3, scipy 1.14.1, clarabel 0.11.1.
- G1: the arm 22c body reproduces J = 2.140226909024852 to 1e-12 and is admissible.
- G2: the embedding into M = 64 keeps J to 1e-11 and is admissible.
- G4: the gradient at M = 64 matches central differences of J to 1e-6 (30 coordinates).
- G6 (new): the finite-difference Hessian at M = 64 is symmetric to 1e-6 before symmetrising. For 3 random unit
  directions, u'Hu matches the Richardson second difference of J (t = 1e-2 and 5e-3, exact for a quartic) to a
  relative 1e-6.
- G3: the reported body is admissible (>= -1e-8), its T1 + T2 split matches J to 1e-9, and a finer quadrature
  (4M panels per pi, 20 Gauss points) agrees to 1e-10.
- G5 (only when a checkpoint exists): it reproduces its J and is admissible.

The unit tests (`test_sqp22f.py`) run first. They include a small family (M = 4, N = 8) on which the SQP must improve
the start by >= 1e-6 and end no worse than scipy's SLSQP on the full constraint set + 1e-6.

## Predictions (with our honest probabilities, written before any run)

- P1 (85 %): all gates pass.
- P2 (50 %), **the main test, against an equal-start control:** the SQP's best admissible J reaches
  2.140065113552 (arm 22e-v1's best at iteration 80, logged at 5,077 s) within 5,077 s on the same tracker clock.
  Graded only on a run that starts from the embedded body, not a resumed one. The Blade is shared with other jobs,
  so the timings are as measured, not controlled.
- P3 (55 %): the SQP stops with "converged" within the budget.
- P4 (90 %): the final body is below LZ by more than 1e-7.
- P5 (45 %): the final J is <= 2.1400 (the halving-gains guess for M = 64 is about 2.13997).
- P6 (3 %): the final J is below the arm 7g record by more than 1e-7.
- P7 (exploratory, graded only if both arm 22f and arm 22e-v2 stop "converged"): their two J values agree to 1e-8.
  That would be an independent check that both found the same M = 64 optimum.

## What each outcome means, decided now

- P3 holds and the mean time per iteration is under 10 minutes: pre-register M = 128 (2,600 variables) from the
  M = 64 body with the same code, plus a doubling-gains check of the limit against the 7g record. The M = 64
  value replaces the guess in that extrapolation.
- Stop by deadline with progress: file -v2 (same code, resumes from the checkpoint).
- P2 fails but P3 holds: the method is slower per unit of progress early on but finishes; report both facts.
- Gate or test failure, or "stalled" far above 22e-v1's value: the method is not ready. Report it as a negative
  result; 22e-v2 stays the M = 64 lane.
- A final J below LZ is a floating-point value of a body with a short description. It is not certified and not a
  record. A certificate would need the hull-rebuild and interval arm used for the record bodies, pre-registered
  separately.

## Deviations

Any deviation is written in an AMENDMENT-ARM22F-*.md file before grading. Pre-registered files are never edited
after they are published.
