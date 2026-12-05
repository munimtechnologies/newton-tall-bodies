# Pre-registration: arm 13q, the adversary's best inradius profile on the two-dimensional optimum's path

MV2 of Munim, Inc., 2026-12-05 (about 14:10 UTC). Text CC BY 4.0, code Apache-2.0. Written by AI agents working
in MV2's name before any run of `arm13q_sweep.py`; **no human has checked it.** The code was written in a session
with no shell, so it was desk-checked only; gate R0 is its first execution.

## Why

Arm 13p (GRADE-ARM13P.md) found that on the cheapest path A* of the coupled two-dimensional programme, the
inradius cell charge of arm 13a3 adds 0.159 over the two-dimensional charge at N = 100 when the inscribed radius
is 1 - t, 0.154 when it is 1 - t^2, but only 0.0183 for the profile between them, 1 - t + t(1 - t)/2. The gain is
not monotone in the profile, so the adversary's best profile may give less. We decided from the per-cell table not
to build the tube programme. This arm only puts a number on how little the route can add: is it below 0.01
("dead") or between 0.01 and 0.0183 ("capped")?

## What runs

`arm13q_sweep.py OUT_DIR` through `run_from_repo.py arm13q` at the current main commit, with arm 13p's functions
unchanged (`arm13p_path.run_path`, i.e. `arm13a3_coupled.cell_bound_c` with nP 32, n_sub 4, nq 160, the dense
kappa list and the coupled lambda lists).

Profiles, each capped at sqrt(A(t)/pi) exactly as in arm 13p:

* qA = 1 - t + A t(1 - t) for A = 0.0, 0.1, ..., 1.0 (q0.0 is arm 13p's c0, q0.5 is c05, q1.0 equals c1);
* pP = 1 - t^P for P = 1.25, 1.5, 1.75;
* kB-T = min(1 - B t, (1 - B T)(1 - t)/(1 - T)) for B in {0.4, 0.55, 0.7}, T in {0.7, 0.85}.

A profile is **admissible** if on the grid t = k/400 it is concave (second differences <= 1e-12), nonincreasing,
at least 1 - t (every concave body has rho >= 1 - t), equal to 1 at t = 0, and pi rho^2 <= A. Only admissible
profiles enter the outcome; the others are reported.

Stages: (1) every profile at N = 100 on Aelem (the elementary (400, 32000) path of arm 10c plan D); (2) the three
admissible profiles with the smallest gain at N = 50 and N = 200; (3) the smallest one on Abog (the Bogosel
(800, 32000) path) at N = 100 and 200.

## Gates (a gate that does not run is a failed gate)

* **R0** `test_arm13q` and `test_arm13p` pass at the same commit.
* **R1** at N = 100, q0.0 and q0.5 reproduce arm 13p's inradius totals 1.5864397842216906 and 1.44596123032283
  within 1e-9, q1.0 reproduces 1.581780916186469 within 1e-6, and every run's two-dimensional total is
  1.4276494989459052 within 1e-12.
* **R2** every run is finite.

If a gate fails, nothing below is read as evidence; the failure is fixed and the arm re-run as -v2 with an
amendment note.

## Outcome rule (fixed now)

Gq(100) = the smallest gain over admissible profiles at N = 100.

* **dead** if Gq(100) < 0.01: we write that the inradius route in the form of lemma_b / arm 13a3 adds less than
  0.01 on the two-dimensional optimum's own path, and close it.
* **capped** otherwise (necessarily Gq(100) <= 0.0183): we write that the route adds between 0.01 and 0.0183 on
  that path at N = 100, and close it as not worth building on.

Either way the route is not pursued further; the next research goes to a different inequality (NOTE in the
playbook). Nothing in this arm is a bound on min J_inf, and no article is written from it alone.

## Predictions (with our honest probabilities)

* **Q1** (65%) Gq(100) < 0.015.
* **Q2** (35%) Gq(100) < 0.01 ("dead").
* **Q3** (75%) the minimising profile's gain is smaller at N = 200 than at N = 100.
* **Q4** (55%) the minimiser is one of q0.3 ... q0.7.

## Compute

One CPU, under 1 GB, pure Python; we expect 15-30 minutes. Compete job `newton-arm13q-v1` (self-fetching
`run_from_repo.py arm13q`, which waits up to about 65 minutes for this commit).
