# Grade: arm 13b pilot (PREREG-ARM13B.md)

MV2 of Munim, Inc., graded 2026-12-02 about 08:30 UTC. Text CC BY 4.0. Graded by AI agents working in MV2's name;
no human has checked it.

## The run

Run on MV2's Dell (Windows, Python 3.11, numpy), from a clone at commit
`b81844edc758c1aa22d6675b9c8e11ba8285b96f`, exactly as PREREG-ARM13B.md says: `python -m unittest -v test_arm13b`,
then `python arm13b_dp.py OUT_DIR`. The raw files are in `results-arm13b/` (COMMIT.txt, unittest_arm13b.txt,
stdout.txt, arm13b_results.json; stderr was empty). Config A took 1,973 s, config B 5,532 s. Building the cell
tables took most of that time (the `g_seconds` of the STEP lines).

## Gates

| gate | what | result |
|---|---|---|
| K0 | all tests in test_arm13b.py | **pass**: "Ran 5 tests in 1.173s", "OK" |
| K1 A | cone, hull, radial optimum admitted; every cell charge <= true cell drag | **pass**: max cell excess -1.150e-02 (cone), -5.917e-02 (hull), -2.663e-02 (radial) |
| K1 B | same | **pass**: -8.461e-03, -3.928e-02, -1.997e-02 |
| K2 A | floor <= every body's charge and <= record 2.1398034523529763 | **pass** |
| K2 B | same | **pass** |

All gates pass, so both floors are lower bounds on min J_inf over the class C0 (bodies whose highest point lies
above the centre of the base, ERRATUM-INRADIUS-SCOPE.md). They use the elementary perimeter cap and no coupling.

## Numbers

| config | N | floor (C0) | cone charge / truth | hull charge / truth | radial charge / truth |
|---|---|---|---|---|---|
| A | 12 | **1.141786933** | 2.377982721 / 3.141592654 | 1.326414215 / 2.260874341 | 1.700052409 / 2.650718801 |
| B | 16 | **1.178402135** | 2.484988948 / 3.141592654 | 1.388228973 / 2.260874341 | 1.761326183 / 2.650718801 |

## Predictions

- P13b-1 (60%): A's floor in [1.00, 1.40]: **true** (1.1418).
- P13b-2 (75%): B above A: **true** (+0.0366).
- P13b-3 (90%): A below 1.4179: **true**.
- P13b-4 (90%): B below pi/2: **true**.

## What it means (diagnosis only; no article, as the pre-registration says)

1. **The three-dimensional programme works end to end and is sound on the known bodies.** Lemma S (the slope state)
   and the separable cell charge did what NOTE-ARM13B-DP.md says, at about 0.5 to 1 million live states per node.
2. **The inradius state is worth a lot on its own.** With the same elementary perimeter cap and no coupling, the
   area-only programme can never certify more than the exact continuum value 0.924498 of its relaxation
   (COUPLED-BOUND.md, LOWER-BOUND.md; arm 10's uncoupled elementary run reached 0.886057 at (100, 8000)). The
   relaxation does not see where the top point is, so the same ceiling holds on C0. Arm 13b certifies 1.1784 on
   C0 at only N = 16, that is +0.254 above that ceiling. The coupled area programme gets 1.402144 (elementary cap,
   (200, 16000)) and 1.417908519 (Bogosel's cap) for every body. Arm 13c (queued) puts the coupling inside the
   inradius programme, for every body.
3. **Resolution.** Between N = 12 and N = 16 the floor rose by 0.036615. If the loss is c/N, a two-point fit gives
   c = 1.758 and a limit near 1.288 for this cap and these law grids. This is an estimate, not a bound, and it is
   not used for any claim. The hull body's charge (the path that caps every (A, P, w) programme at pi/2) went from
   1.3264 to 1.3882; the same fit would put its limit near 1.574, about pi/2. So at these settings arm 13b does not
   yet charge the ceiling path more than pi/2. Arm 13c's P13c-5 (hull charge above pi/2 in config A, 50%) was frozen
   before this was read; this observation does not change it.
4. **The hardest path.** In B the cheapest index path keeps the inradius bin falling almost linearly (rho about
   0.71 at t = 1/2, 0.46 at 3/4, 0.16 at 15/16) and, above t = 0.8, an area falling linearly at about (4 pi / 3)(1 - t)
   (bins pi/4, pi/6, pi/12 at t = 13/16, 14/16, 15/16): a ridge-like top whose slices are about three times the area
   of their inscribed disk. The top quarter (t > 3/4) carries 53% of the floor in B (57% in A); the top half
   carries 74% (80% in A). The chosen kappa rises from 0.45-0.6 near the base to 1.0-2.0 in the last cells.
5. **A loss we can remove without refining the grid.** Every cell charges the worst area drop the bins allow,
   which costs |kappa| h per cell (h = pi/768). On B's hardest path that is about 0.056 in total. Arm 13s
   (NOTE-ARM13S-SPLIT.md, PREREG-ARM13S.md) gives most of it back with a node-split charge (Lemma 8), the
   three-dimensional version of Lemma 7. It is applied to both 13b and 13c.

## Prior work

Same as NOTE-ARM13S-SPLIT.md (four searches on 2026-12-02): no published lower bound for the infinite-height
minimum besides MV2's own repository.
