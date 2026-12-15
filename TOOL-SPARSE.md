# Tool: sparse constraints for the zonoid-schedule family (written before its check ran)

Written 2026-12-15 (about 23:55 UTC) by AI agents working in MV2's name, before the check job ran. Text CC BY 4.0,
code Apache-2.0 (`jobsp/zonoid_sparse.py`, `jobsp/test_zonoid_sparse.py`, `jobsp/check_sparse.py`,
`jobsp/fetchsp.py`). Desk-checked only; no human expert has checked it. This is a tool for the next stage of the
zonoid family (arms 20-22), not a result.

## Why

The zonoid-schedule bodies (level sets: a shrinking disk plus segments in M directions, `zonoid20.py`) converged
at M = 32 to J_inf = 2.140226909 (GRADE-ARM22C.md). The gains per doubling of M were 1.36e-3, 1.07e-3 and
5.2e-4; if they keep halving, the family's limit is near 2.13973, below the certified arm 7g record 2.13976360.
Arms 22e/22f (M = 64) and 22g (M = 128) are queued. Placing the next point, M = 256 (130 x 40 = 5,200 slopes,
46,111 linear rows at N = 40), with the arm 22f trust-region SQP needs the constraint matrix, and
`Family.constraints` builds it dense: about 1.9 GB at M = 256, against 2 GB sealed jobs. Each row has at most
2C + 2 nonzeros or N nonzeros, so a CSR copy needs about 128 MB.

## What the code does

- `constraints_sparse(fam, e, l_fix, fix_A)`: the rows of `Family.constraints` in the same order with the same
  floating-point values, built vectorised as CSR. The angle grid, kappa and the class |cos| matrix come from
  `zonoid20` unchanged; only the assembly is new.
- `reference_rows`: the loops of `Family.constraints` copied literally, yielding one dense row at a time, so the
  sparse matrix can be compared with the original construction where the dense matrix does not fit.
- `row_norm1`, `dense_row`, `shape_info`: helpers (sqp22f's row filter needs the row 1-norms as a 1-D array).
- `kkt_residual_sparse`: the KKT residual of `zonoid20.kkt_residual` by bounded sparse least squares instead of
  dense NNLS. It is approximate (never below the exact value, up to rounding) and is only reported, never gated.

## Pass criteria (job `newton-sparse-check-v1`, 1 CPU, 1.5 GB)

- Unit tests (`test_zonoid_sparse`): bitwise equality with `Family.constraints` for M = 1, 2, 3 (non-symmetric),
  4, 5 (non-symmetric), 8 and 16, meshes of 1, 2 and 5 steps, with and without l_fix and fix_A; the reference
  loops equal `Family.constraints`; the streaming comparison detects a one-entry change; 11,647 rows and 1,360
  variables at M = 64, N = 40 (the arm 22e-v1 log).
- T0 numpy 2.1.3 and scipy 1.14.1. T1 bitwise equality with `Family.constraints` at M = 32 and 64, N = 40 (and
  l_fix = 0.5 at M = 64). T2 row-by-row bitwise equality with the reference loops at M = 128 and M = 256.
- Expected (desk numbers): M = 256 has 46,111 rows, 5,200 columns, at most 10,638,460 nonzeros, CSR about
  128 MB, dense 1,918 MB. M = 128: 23,135 rows, 2,640 columns. Expected outcome: all pass (85 %); a failure
  is reported as it is, fixed in a new version and re-checked before any M = 256 arm uses the code.
- Measured only: build and matrix-vector seconds, peak memory, and the KKT residual of the converged arm 22c
  body (dense NNLS, 4.9e-8 in GRADE-ARM22C.md, against the sparse value).

## What it is for

If arm 22g converges at M = 128 with J at most 2.13990 (its prediction P6), an arm at M = 256 is pre-registered
with this assembly, starting from the M = 128 body, to test whether the family passes the arm 7g record. The
other costs at M = 256 (a dense 5,200 x 5,200 Hessian by 10,400 gradient calls, its eigendecomposition and the
QP) will be read from arm 22g's per-iteration timings first.
