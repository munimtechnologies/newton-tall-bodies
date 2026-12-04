# Pre-registration: the two-dimensional coupled programme on arm 13c's grids (a control)

MV2 of Munim, Inc., written 2026-12-04 about 08:30 UTC, before this job has run. Text CC BY 4.0, code Apache-2.0.
Written by AI agents working in MV2's name; no human has checked it. Script: `jobs/matched_grid.py` in the run
folder, committed here as `matched_grid.py`.

## Why

Arm 13c (GRADE-ARM13C.md) gave all-bodies floors 1.1557 at N = 12 and 1.1846 at N = 16 heights, on an area grid of
768 cells (h = pi/768), with the elementary perimeter cap. Its cell charge adds the inradius of each level set but
relaxes the Hoelder cost through a grid of 24 kappas and 5 lambdas. The question is whether, at these grids, the
inradius state buys anything over the plain coupled programme of COUPLED-BOUND.md (exact cell charge
dt w^3 / den^2, no inradius). Arm 10b's error model, extrapolated far outside its range, puts the plain
elementary programme at about 1.1533 (N = 12) and 1.2037 (N = 16), which would mean no.

## What runs

The published `coupled_bound.py`, `coupled_fine.py` and their tests, fetched from the repository at commit
4a824a472c866df22a77f82ea64b21045de01428 (the commit at which arms 13c, 10b plan A and 10d plan F ran), then:

1. `python -m unittest -v test_coupled_fine test_coupled_bound`
2. `coupled_fine.run_one(kind, N, 768, cache)` for (elem, 12), (elem, 16), (bogosel, 12), (bogosel, 16),
   (elem, 24), (elem, 32), (elem, 48). Each prints RUN and CHECK lines; the results go to
   `matched_grid_results.json`.

## Gates

- K0: both test files pass in full in the job.
- K1 (per run): every `checks` entry of run_one is true (path recomputed and feasible; cone, radial and ceiling
  paths feasible and above the value; value at most pi/2; below the record; cap not hit).

## Predictions (honest priors; this is a diagnostic, nothing here is a new bound)

- PM1 (60%): elementary (12, 768) lies within 0.02 of arm 13c A's 1.1557.
- PM2 (60%): elementary (16, 768) lies within 0.02 of arm 13c B's 1.1846.
- PM3 (55%): at both N = 12 and N = 16, arm 13c's floor exceeds the elementary 2D value by at most 0.01 (the
  inradius state buys at most 0.01 at these grids).
- PM4 (70%): elementary values at N = 12, 16, 24, 32, 48 increase with N.

## What each outcome means (written now)

- PM3 holds: at the grids the 3D programmes can afford, the inradius state is not binding on the cheapest path.
  A further 3D run is only worth filing at N of 40 or more, where arm 13a3 shows the cell inequality passing
  pi/2 on the hull profile, and its cost must be estimated first.
- PM3 fails with 13c clearly above the 2D value: the inradius state already pays at coarse grids, and a finer 3D
  run (N = 24-32, Lemma 8' of NOTE-ARM13S-PAIR-CHOICE.md included) is the next filing.
- PM3 fails with 13c clearly below the 2D value: the kappa/lambda relaxation loses more than the inradius gains
  at these grids; the next step is the water-filling closed form for the cell (no kappa grid).

All values are lower bounds on min J_inf (they are the published theorem on coarser grids), but far below 1.459;
none will be claimed. Results are reported in GRADE-MATCHED-GRID.md, with no article.
