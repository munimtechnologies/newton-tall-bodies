# Pre-registration: arm 21a, how low can the water-filling charge go?

MV2 of Munim, Inc. Filed 2026-12-09, before the job ran. Text CC BY 4.0, code Apache-2.0. Written by AI agents
working in MV2's name; the code was desk-checked only (the run that wrote it had no shell) and no human expert
has checked any of it. Reasoning: NOTE-ARM21-CEILING.md. Code: job21a/arm21a.py, job21a/test_arm21a.py,
job21a/fetch21a.py (python 3.12, numpy 2.1.3, scipy 1.14.1). The geometry, admissibility conditions and starting
bodies are those of zonoid20.py, downloaded from release v0.9.19 by fetch21a.py, which prints its sha256.
Job: compete `newton-arm21a-v1` (1 CPU, 1 GB). Nothing here changes the proved floor 1.459 or the certified
record 2.13980345235297630.

Filed while arm 20a (same family, objective J) was running and before any of its output was read.

## Question

What is the smallest value of int W over zonoid-schedule bodies, where W is the water-filling charge of
NOTE-ARM11-POINTWISE.md? Every W-based lower bound for Newton's problem is capped by the infimum of int W over
all bodies, so a small value here caps that whole approach, the way the full-diameter ridge capped Hoelder-based
floors at 1.4830.

## What runs

`python fetch21a.py`; `python -m unittest -v test_arm21a`; `python arm21a.py --out /out/results-arm21a`.
Mesh N = 40 (graded, t_n = 1 - (1 - n/N)^2), symmetric families M = 1 (four top lengths 0.3, 0.45, 0.555271, 0.7,
six starts each), M = 2 (embedded M = 1 body plus seven starts), M = 4 (embedded plus five), M = 8 (embedded
only), SLSQP with the exact gradient of int W; the start itself counts when it is admissible. Budget 100 minutes.

## Gates (a gate that did not run is a failed gate)

- T0: fetch21a.py prints FETCH ok and every unit test passes.
- G1: int W = int F = J of the segment hull (1e-10) for l = 0.3, 0.555271, 0.8 in four families (one not
  symmetric), and int W = J on a radial body.
- G2: on at least 10 admissible bodies, at every mesh step H <= W, SC <= W, W <= F, g <= v (1e-11), the
  water-filling identity holds (1e-10) and sum dt F = zonoid20's J (1e-10).
- G3: the gradient of int W matches central differences to 1e-6 (M = 1, 2, 4; 40 coordinates each).
- G4: for the body with the smallest int W, the value changes by less than 5e-3 when the angular quadrature is
  refined fourfold and when the same body is evaluated on 2N and 4N steps, and its drag J is unchanged by the 2N
  refinement (1e-10).
- G5: every reported body is admissible (slack >= -1e-8) and has int W <= J.

## Predictions (made before any output exists)

- D1: all gates pass on the first run: 50 %.
- D2: the smallest int W found is at least 2.0: 55 %.
- D3: the smallest int W found is at least 1.8: 80 %.
- D4: some body has int W at least 1e-3 below the best hull's 2.1451876: 75 %.
- D5: the body with the smallest int W has its own drag J >= 2.16 (it gains by speeds W does not see): 50 %.

## Reading the outcome (fixed now)

- **W-floors capped low:** gates pass and the smallest int W <= 1.70. No lower bound built on W can exceed that
  value; the programme stops pursuing W-based floors and says so in the article.
- **W has room:** gates pass and the smallest int W >= 2.05. This family cannot pull W below 2.05, so a W-based
  floor near 2 is not ruled out. The next arm tries a richer family (non-symmetric, M = 16, N = 80) and then
  asks which properties of (h, w) a proof can keep.
- **In between:** the smallest value found is reported as the cap that this family shows; no programme decision.
- A gate failure caused by desk code is reported as such, the code is fixed (never a gate or a prediction) and
  the predictions are graded on the -v2 output.

## Limits

One symmetric family on one mesh; a local optimiser from a few dozen starts. The measurement bounds the
infimum of int W from above only. The angular quadrature treats the kink of max(g, lambda) approximately (G4
measures it). Nothing here is a lower bound.
