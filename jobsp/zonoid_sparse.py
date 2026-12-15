#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Sparse assembly of the zonoid-schedule constraints (zonoid20.py v0.9.19, Family.constraints), for M >= 256.

Why: Family.constraints builds a dense matrix row by row. Its size is about (2 nang N + C N) x (C + 1) N with
nang = 2M + 1 for symmetric families, so at N = 40 it is ~127 MB at M = 64, ~490 MB at M = 128 and ~1.9 GB at
M = 256, too much for MV2's 2 GB sealed jobs. Every row has at most 2C + 2 nonzeros ("v >= 0" and "v nondecreasing"
rows) or at most N nonzeros (cumulative rows), so a CSR copy at M = 256 needs ~130 MB.

What is new here (everything else is zonoid20 unchanged):

- constraints_sparse(fam, e, l_fix, fix_A) -> (Gs, cvec, Es, rhs): the same rows in the same order with the same
  floating-point values as fam.constraints(e, l_fix, fix_A), as scipy.sparse CSR matrices. The angle grid, kappa
  and the |cos| class matrix come from fam.angle_grid() and fam.absmat(), so only the assembly is new.
- reference_rows(fam, e, l_fix, fix_A): a generator that yields the dense rows one at a time, a literal copy of
  the loops of Family.constraints. It lets a check compare the sparse matrix with the original construction at
  sizes where the dense matrix does not fit, one row at a time. Unit tests check the generator against
  fam.constraints itself at small M.
- row_norm1(Gs): the row 1-norms as a 1-D array (np.abs(dense).sum(axis=1) in sqp22f; a sparse .sum returns a
  2-D matrix, which would broadcast wrongly in sqp22f.rows_in_reach).
- kkt_residual_sparse(g, Gs, cvec, Es, y): the quantity of zonoid20.kkt_residual (relative distance of the
  gradient from the cone of active constraint normals plus the span of the equality normals) by bounded sparse
  least squares (scipy lsq_linear, trf + lsmr) instead of dense NNLS. Approximate: it can only be above the exact
  value (up to rounding), and it is reported next to the dense value wherever both fit.

Variables are y = Y.ravel() with Y of shape (C + 1, N): index k * N + n for row k (0 = disk slope p', 1 + c =
class c) and mesh step n.
"""
import numpy as np
from scipy import sparse


def _index_dtype(*sizes):
    return np.int32 if max(sizes) < 2 ** 31 - 1 else np.int64


def _facs(fam):
    ang, kappa = fam.angle_grid()
    facs = (1.0,) if kappa == 1.0 else (1.0, 1.0 / kappa)
    return ang, facs


def shape_info(fam, e):
    """(rows, columns, nonzeros upper bound, dense MB) of the inequality matrix without building it."""
    N = len(e) - 1
    ang, facs = _facs(fam)
    R1 = len(ang) * len(facs)
    rows = R1 * N + N + (fam.C - 1) * (N - 1) + (N - 1)
    nv = (fam.C + 1) * N
    nnz = R1 * (1 + fam.C) + (N - 1) * R1 * (2 + 2 * fam.C) + N * (N + 1) // 2 \
        + (fam.C - 1) * (N - 1) * N // 2 + (N - 1) * N // 2
    return {"rows": int(rows), "cols": int(nv), "nnz_max": int(nnz), "dense_mb": rows * nv * 8 / 1e6,
            "csr_mb_max": (nnz * (8 + 4) + (rows + 1) * 4) / 1e6}


def constraints_sparse(fam, e, l_fix=None, fix_A=False):
    """(Gs, cvec, Es, rhs) with Gs @ y + cvec >= 0 and Es @ y = rhs, equal entry for entry to
    fam.constraints(e, l_fix=l_fix, fix_A=fix_A) (module docstring)."""
    e = np.asarray(e, float)
    N = len(e) - 1
    if N < 1:
        raise ValueError("the mesh needs at least one step")
    dt = np.diff(e)
    C = int(fam.C)
    nv = (C + 1) * N
    ang, facs = _facs(fam)
    nang, nf = len(ang), len(facs)
    Am = fam.absmat(ang)                                            # (nang, C)
    fa = np.asarray(facs, float)
    coef = (fa[None, :, None] * Am[:, None, :]).reshape(nang * nf, C)   # row j * nf + f -> fac_f * Am[j, :]
    R1 = nang * nf
    n_rows = R1 * N + N + (C - 1) * (N - 1) + (N - 1)
    it = _index_dtype(n_rows, nv)
    ccols = ((1 + np.arange(C)) * N).astype(np.int64)              # column of (class c, step 0)
    R_, C_, D_ = [], [], []

    # block 1: v >= 0 at t = 0+ (rows 0 .. R1 - 1): y[0] - fac * sum_c Am[j, c] y[(1 + c) N] >= 0
    r1 = np.arange(R1, dtype=np.int64)
    R_ += [r1, np.repeat(r1, C)]
    C_ += [np.zeros(R1, np.int64), np.tile(ccols, R1)]
    D_ += [np.ones(R1), (-coef).ravel()]

    # block 2: v nondecreasing between steps n and n + 1, n = 0 .. N - 2 (rows R1 + n R1 + (j nf + f))
    if N > 1:
        nn = np.arange(N - 1, dtype=np.int64)
        rr = (R1 + nn[:, None] * R1 + r1[None, :]).ravel()          # (N - 1) * R1, n outer
        nrep = np.repeat(nn, R1)
        R_ += [rr, rr]
        C_ += [nrep + 1, nrep]
        D_ += [np.ones(rr.size), -np.ones(rr.size)]
        rrc = np.repeat(rr, C)
        base = (nn[:, None, None] + ccols[None, None, :])           # (N - 1, 1, C) -> class columns at step n
        colp = np.broadcast_to(base + 1, (N - 1, R1, C)).ravel()
        colm = np.broadcast_to(base, (N - 1, R1, C)).ravel()
        R_ += [rrc, rrc]
        C_ += [colp, colm]
        D_ += [np.broadcast_to(-coef[None], (N - 1, R1, C)).ravel(),
               np.broadcast_to(coef[None], (N - 1, R1, C)).ravel()]

    # block 3: b_c(t_{n+1}) >= 0 (cumulative), n < N for c = 0 and n < N - 1 for c >= 1
    row = R1 * N
    for c in range(C):
        last = N if c == 0 else N - 1
        if last <= 0:
            continue
        tn, tm = np.tril_indices(last)
        R_.append((row + tn).astype(np.int64))
        C_.append(((1 + c) * N + tm).astype(np.int64))
        D_.append(dt[tm].copy())
        row += last

    # block 4: 1 - p(t_{n+1}) >= 0, n = 0 .. N - 2 (constant 1)
    first4 = row
    if N > 1:
        tn, tm = np.tril_indices(N - 1)
        R_.append((row + tn).astype(np.int64))
        C_.append(tm.astype(np.int64))
        D_.append(-dt[tm])
        row += N - 1
    if row != n_rows:
        raise AssertionError("row count %d != %d" % (row, n_rows))

    rows = np.concatenate(R_).astype(it)
    cols = np.concatenate(C_).astype(it)
    data = np.concatenate(D_)
    del R_, C_, D_
    Gs = sparse.csr_matrix((data, (rows, cols)), shape=(n_rows, nv))
    del rows, cols, data
    Gs.sum_duplicates()
    Gs.sort_indices()
    cvec = np.zeros(n_rows)
    cvec[first4:] = 1.0

    # equalities
    er, ec, ed, rhs = [], [], [], []
    k = 0
    if fix_A:
        er.append(np.arange(N))
        ec.append(np.arange(N))
        ed.append(np.ones(N))
        rhs += [1.0] * N
        k = N
    else:
        er.append(np.zeros(N, np.int64))
        ec.append(np.arange(N))
        ed.append(dt.copy())
        rhs.append(1.0)
        k = 1
    for c in range(C):
        if c == 0 and l_fix is None:
            continue
        er.append(np.full(N, k, np.int64))
        ec.append((1 + c) * N + np.arange(N))
        ed.append(dt.copy())
        rhs.append(float(l_fix) if c == 0 else 0.0)
        k += 1
    Es = sparse.csr_matrix((np.concatenate(ed), (np.concatenate(er), np.concatenate(ec))), shape=(k, nv))
    Es.sum_duplicates()
    Es.sort_indices()
    return Gs, cvec, Es, np.array(rhs, float)


def reference_rows(fam, e, l_fix=None, fix_A=False):
    """Yields ("ineq", row, cst) for every inequality row and then ("eq", row, rhs) for every equality row, in the
    order of Family.constraints, built by the same loops (a literal copy, one row at a time)."""
    N = len(e) - 1
    dt = np.diff(e)
    nv = (fam.C + 1) * N
    ang, kappa = fam.angle_grid()
    nang = len(ang)
    facs = (1.0,) if kappa == 1.0 else (1.0, 1.0 / kappa)
    Am = fam.absmat(ang)
    for j in range(nang):
        for fac in facs:
            r = np.zeros(nv)
            r[0] = 1.0
            for c in range(fam.C):
                r[(1 + c) * N] = -fac * Am[j, c]
            yield "ineq", r, 0.0
    for n in range(N - 1):
        for j in range(nang):
            for fac in facs:
                r = np.zeros(nv)
                r[n + 1] = 1.0
                r[n] = -1.0
                for c in range(fam.C):
                    r[(1 + c) * N + n + 1] = -fac * Am[j, c]
                    r[(1 + c) * N + n] = fac * Am[j, c]
                yield "ineq", r, 0.0
    for c in range(fam.C):
        last = N if c == 0 else N - 1
        for n in range(last):
            r = np.zeros(nv)
            r[(1 + c) * N: (1 + c) * N + n + 1] = dt[: n + 1]
            yield "ineq", r, 0.0
    for n in range(N - 1):
        r = np.zeros(nv)
        r[: n + 1] = -dt[: n + 1]
        yield "ineq", r, 1.0
    if fix_A:
        for n in range(N):
            r = np.zeros(nv)
            r[n] = 1.0
            yield "eq", r, 1.0
    else:
        r = np.zeros(nv)
        r[:N] = dt
        yield "eq", r, 1.0
    for c in range(fam.C):
        if c == 0 and l_fix is None:
            continue
        r = np.zeros(nv)
        r[(1 + c) * N: (2 + c) * N] = dt
        yield "eq", r, (float(l_fix) if c == 0 else 0.0)


def dense_row(Ms, i):
    """Row i of a CSR matrix as a dense 1-D array (no copy of the whole matrix)."""
    out = np.zeros(Ms.shape[1])
    a, b = Ms.indptr[i], Ms.indptr[i + 1]
    out[Ms.indices[a:b]] = Ms.data[a:b]
    return out


def compare_streaming(fam, e, Gs, cvec, Es, rhs, l_fix=None, fix_A=False):
    """Row-by-row comparison of the sparse matrices with reference_rows. Returns a dict with the number of rows
    checked and of mismatching rows (bitwise equality), and the first mismatch."""
    gi = qi = 0
    bad = 0
    first = None
    for kind, r, c in reference_rows(fam, e, l_fix=l_fix, fix_A=fix_A):
        if kind == "ineq":
            ok = gi < Gs.shape[0] and np.array_equal(dense_row(Gs, gi), r) and float(cvec[gi]) == float(c)
            idx = gi
            gi += 1
        else:
            ok = qi < Es.shape[0] and np.array_equal(dense_row(Es, qi), r) and float(rhs[qi]) == float(c)
            idx = qi
            qi += 1
        if not ok:
            bad += 1
            if first is None:
                first = (kind, idx)
    same_shape = bool(gi == Gs.shape[0] and qi == Es.shape[0])
    return {"ineq_rows": gi, "eq_rows": qi, "bad_rows": bad, "first_bad": first, "same_shape": same_shape,
            "pass": bool(bad == 0 and same_shape)}


def row_norm1(Gs):
    """Row 1-norms of a sparse (or dense) matrix as a 1-D float array."""
    if sparse.issparse(Gs):
        return np.asarray(abs(Gs).sum(axis=1), float).ravel()
    return np.abs(np.asarray(Gs, float)).sum(axis=1)


def kkt_residual_sparse(g, Gs, cvec, Es, y, act_tol=1e-7, tol=1e-12, max_iter=2000):
    """(relative residual, info): min over lam >= 0 (active rows) and free mu of |Gs_act' lam + Es' mu - g|,
    divided by max(1, |g|), as in zonoid20.kkt_residual, by scipy.optimize.lsq_linear (trf, lsmr)."""
    from scipy.optimize import lsq_linear
    g = np.asarray(g, float).ravel()
    y = np.asarray(y, float).ravel()
    s = Gs @ y + cvec
    act = np.flatnonzero(s <= act_tol)
    A = sparse.hstack([Gs[act].T, Es.T]).tocsr()
    lb = np.concatenate([np.zeros(len(act)), np.full(Es.shape[0], -np.inf)])
    ub = np.full(A.shape[1], np.inf)
    info = {"active_rows": int(len(act)), "columns": int(A.shape[1])}
    try:
        res = lsq_linear(A, g, bounds=(lb, ub), method="trf", tol=tol, lsmr_tol="auto", max_iter=max_iter)
    except Exception as exc:  # reported, never hidden
        info["error"] = repr(exc)
        return None, info
    rn = float(np.linalg.norm(A @ res.x - g))
    info.update({"status": int(res.status), "nit": int(res.nit), "message": str(res.message)})
    return rn / max(1.0, float(np.linalg.norm(g))), info
