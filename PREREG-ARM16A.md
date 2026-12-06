# Pre-registration: arm 16a, can a polar-moment state lift the coupled floor on its own optimal path?

MV2 of Munim, Inc. Text CC BY 4.0, code Apache-2.0. Written 2026-12-06 by AI agents working in MV2's name, before
`arm16a_moment_path.py` or `test_arm16a.py` was ever run (no shell was available when they were written; they are
desk-checked only). No human expert has checked this. It does not depend on the outcome of arms 14 or 15, which are
still running.

## Question

The proved floor for Newton's problem at infinite height is 1.459 (1.440 elementary). It comes from a dynamic
programme (DP) with state "area of the level set" and a perimeter cap. The best known body costs 2.1398. Arm 15 asks
whether moment information can see the record body's Hoelder loss. This arm asks the question a floor needs
answered: if the DP also carries the polar moment \(J_0\) of each level set about the disk centre, and charges each
level with the bound of NOTE-ARM16-MOMENT-STATE.md (Lemmas M1 to M4, with the perimeter cap of Lemma M3,
\(J_0 \ge A P^2 / 192\)), how much can its floor rise?

Lemma M5 of the note shows that without M3 the answer is exactly zero: an adversary keeps \(J_0\) at the centred-disk
value. So the question is whether M3, a crude but proved coupling, is enough.

## Method (as in arm 13p)

The new DP's minimum is at most its charge on the old optimal area path \(A^*\) with the adversary's best \(J_0\)
path. So the gain the new DP could give is at most

gain(A*) = min over admissible J0 paths [ sum over cells dt x G_cell(J0, a) ] - sum over cells dt x w^3 / Pc^2.

`arm16a_moment_path.py` computes it for the stored cheapest paths of arm 10c (`Aelem`, value 1.44085, and `Abog`,
value 1.45958, in `results10c/plan-D/split_out/coupled_split_results.json`) and for two controls (`cone`,
`ceiling`). The cell arithmetic is that of `arm13p_path.continuum_2d` (midpoint rule, elementary U for every path, as
arm 13p did). The adversary's best \(J_0\) path is found by an exact DP on a grid of deviations from the centred-disk
path (the disk path itself is on every grid). Grids (time cells, deviation points): (100, 2001), (200, 4001),
(400, 8001), (400, 16001); the last is the result. Admissible \(J_0\) paths: \(J_0(0) = \pi/2\),
\(A^2/(2\pi) \le J_0 \le A - A^2/(2\pi)\) at every node, \(0 \le a = -J_0' \le w\), \(4 J_0 \le \hat P\) on every cell.

Nothing here is a floor. Run with `python run_arm16a.py OUT_DIR` (downloads this repo's main tarball, runs
`test_arm16a` and then the script).

## Gates (a gate that did not run is a failed gate)

- Q0: `test_arm16a` passes at the same commit (Lemmas M1 to M3 on 400 random convex polygons in the unit disk, the
  closed form and monotonicity of the M4 charge, Lemma M5, the DP against brute force on small cases).
- Q1: every run's baseline equals `arm13p_path.continuum_2d` at the same number of cells within 1e-12; the `Aelem`
  baseline at the finest grid lies in [1.44085 - 0.02, 1.50] (the path is read correctly).
- Q2: cone baseline within 1e-3 of \(\pi\).
- Q3: cone gain of the DP at the finest grid at most 1e-6 (a body with zero speed variance is not charged extra).
- Q4: every gain is at least -1e-12, and the DP total is never above the disk-path total.
- Q5: no node without an admissible state.
- Q6: the (400, 16001) DP total is not above the (400, 8001) one (nested grids).

## Outcome rule (fixed now)

G* = max(gain_upper on Aelem, gain_upper on Abog) at (400, 16001), where gain_upper = min(DP, disk path) - baseline.

- G* < 0.01: **dead.** A (A, J0) moment-state DP with Lemmas M1 to M4 cannot lift the floor by 0.01. The G1 moment
  route is closed. Next moment idea must be translation invariant (centroid and second-moment tensor) or come with a
  sharper perimeter coupling than M3.
- G* >= 0.03: **alive.** Build arm 16, the rigorous cell-wise (A, J0) DP, on Inspiron.
- Otherwise: unclear. Read the bins (Hoelder-cap part versus moment part) before deciding.
- Any gate fails: no outcome. Fix the code (never the gate) in a dated amendment and re-run.

## Predictions (probabilities written now)

- C1: all gates pass on the first run: 70%.
- C2: outcome dead (G* < 0.01): 60%.
- C3: on Abog the DP is strictly below the disk path by more than 1e-4 (the adversary has to leave the centred-disk
  path, because near the top M3 binds there): 75%.
- C4: more than half of Abog's gain comes from t >= 0.8: 55%.
- C5: of Abog's gain along the adversary's path, the Hoelder-cap part (M3 lowering the perimeter cap) is larger
  than the moment part: 60%.

## Limits

Only the single test function \(|x|^2\) about the disk centre is used. The constant 192 in M3 is crude; a sharper
general inequality between polar moment, area and perimeter would raise the gain. The test charges paths with a
midpoint rule, not rigorous cells, and with the elementary perimeter cap U for the Bogosel path, as arm 13p did.
