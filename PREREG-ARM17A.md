# Pre-registration: arm 17a, the ridge ceiling and what the sharper charges see on real bodies

MV2 of Munim, Inc. Text CC BY 4.0, code Apache-2.0. Written 2026-12-07 by AI agents working in MV2's name, before
`ridge_shape.py` or `test_ridge_shape.py` was ever run (no shell was available; both are desk-checked only). No
human expert has checked this. Reasoning: NOTE-ARM17-RIDGE.md.

## Questions

1. **Ceiling.** NOTE-ARM17-RIDGE.md argues that no Hoelder-only floor can pass the Hoelder path cost of the
   full-diameter ridge B_1 (hull of the unit disk and the diameter at height 1), about 1.483 by hand. What is the
   number, and do the published floors survive on this body and its relatives?
2. **Headroom of the variance route.** How much of each body's Hoelder loss does the lemma term 2 m V capture, and
   what is the smallest H + lemma over the bodies tried? (If that minimum were near 1.5, bounding the speed variance
   would not be worth a programme.)
3. **Headroom of the pointwise charge.** How much of the record body's Hoelder loss does the water-filling charge
   Phi_t of NOTE-ARM11-POINTWISE.md capture when it is given the body's true level sets? It is exact on hull bodies;
   the record body is a hull of points at many heights.

Nothing here is a floor.

## What runs

`python run_arm17a.py OUT_DIR` (tests, then `ridge_shape.py`). Level sets are exact support-function envelopes as in
arm 14, with every direction kept. Bodies: the top-segment hulls B_a for a = 0, 0.25, 0.5, 0.55527, 0.75, 0.9, 1;
the offset-apex cone (0.4, 0, 1); the certified record body (150 points). Grids (normals, levels): (2048, 1000) and
(4096, 2000); the finer is the result. Per body: J, H (Hoelder), W (water-filling charge), SC (shape charge),
lemma term, C with the elementary and Bogosel perimeter bounds, and capture = (X - H) / (J - H).

Exploratory, not in the outcome rule: 49 two-level ridges (top segment of half-length a in {0.4, ..., 1}, plus rim
points (+-1, 0) at height z1 in {0.3, ..., 0.9}) at (1024, 400) with `gap_anatomy.run_one`: the smallest H and the
smallest H + lemma.

## Gates (a gate that did not run is a failed gate)

- T0: `test_ridge_shape` passes at the same commit.
- T1: on every B_a, J within 2e-3 of pi - 4a + (3 pi/2) a^2 - (4/3) a^3, H within 2e-3 of the quadrature of the
  closed forms of w and P, and int w dt within 1e-3 of pi on every body.
- T2: on every B_a and the offset-apex cone, SC = J and W = J within a relative 1e-8 (v = g on hull bodies).
- T3: v >= g at every (direction, level) of every body (tolerance 1e-9), and H <= W <= F, SC <= W per level
  (relative 1e-9).
- T4: record J within 1e-3 of 2.13980345235, record H within 2e-3 of arm 14's 1.776648600, apex J exact within 2e-3.
- T5: C_bogosel >= 1.459 - 1e-3 and C_elementary >= 1.440 - 1e-3 on every B_a and the record body, and
  C_elementary >= 1.440 - 3e-3 on every scanned ridge. (A real body's path cost below a published floor would refute
  the floor or expose a bug; either way it must be reported.)
- T6: J, H and W of the record body and of B_1 agree between the two grids within 2e-3.

## Outcome rules (fixed now)

- **Ceiling.** R = H(B_1) on the fine grid. R < 1.50: "exhausted": Hoelder-only floors can gain at most R - 1.459,
  and we build no further arm that only sharpens perimeter or path constraints. Otherwise "open".
- **Pointwise charge on the record.** cW = (W - H) / (J - H) on the record body. cW >= 0.8: "sees": the record
  body is close to a hull body in the sense that matters, and the directional programme should be built on
  v >= g with monotone speeds. cW < 0.5: "misses": most of the record's loss comes from fronts that speed up, and
  the next charge must use the speeds themselves. Otherwise "mixed".
- Any gate fails: no outcome. Fix the code (never the gate) in a dated amendment and re-run as -v2. If T5 fails
  with every other gate passing, the published floor is examined first, in the open.

## Predictions (probabilities written now)

- D1: all gates pass on the first run: 65 %.
- D2: R lies in [1.478, 1.488]: 85 %.
- D3: cW >= 0.8 on the record body: 75 %; cW >= 0.9: 50 %.
- D4: the lemma capture on B_1 lies in [0.65, 0.77]: 80 %.
- D5: some scanned two-level ridge has H below H(B_1) by more than 0.005: 50 %.
- D6: the smallest H + lemma over all bodies run is at least 1.9: 70 %.

## Limits

One family of bodies and one record body; the scan is coarse and exploratory. The ceiling statement concerns bounds
whose level charge is at most the Hoelder charge; it says nothing about arm 13's charge or any future one. The
equal-angle polygons carry an O((2 pi / K)^2) error and the midpoint rule an O(dt) error at the kinks of v.
