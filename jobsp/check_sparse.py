#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Check of the sparse zonoid constraint assembly at the sizes the M = 128 and M = 256 arms need (TOOL-SPARSE.md).

T0 versions equal the pins. T1 bitwise equality with zonoid20.Family.constraints at M = 32 and M = 64 (N = 40),
default options and l_fix = 0.5. T2 row-by-row bitwise equality with the literal reference loops at M = 128 and
M = 256 (N = 40), where the dense matrix is 0.49 GB and 1.9 GB. Measured (not gated): build seconds and memory,
sparse matrix-vector seconds, and the KKT residual of the converged arm 22c body (M = 32) by dense NNLS
(zonoid20.kkt_residual) and by the sparse bounded least squares, and of its M = 64 embedding by the sparse one.
Output: stdout lines VERSIONS / CHECK / MEASURE / GATE / SUMMARY and sparse_check.json in --out.
"""
import argparse
import json
import os
import resource
import sys
import time

import numpy as np
import scipy

import zonoid20 as Z
import zonoid_sparse as S

PINS = {"numpy": "2.1.3", "scipy": "1.14.1"}
N_STEPS = 40


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def load_body(path, key="M32_continue"):
    with open(path) as f:
        b = json.load(f)["measure"][key]
    return int(b["M"]), np.array(b["mesh"], float), np.array(b["slopes"], float), float(b["J"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results-sparse")
    ap.add_argument("--results", default="arm22_m32c_results.json")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t_start = time.time()
    R = {"tool": "sparse zonoid constraints (TOOL-SPARSE.md)", "gates": {}, "measure": {}}
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__}
    R["versions"] = versions
    print("VERSIONS " + " ".join("%s=%s" % kv for kv in versions.items()), flush=True)
    G = R["gates"]

    def save():
        R["seconds"] = time.time() - t_start
        R["peak_rss_mb"] = rss_mb()
        with open(os.path.join(args.out, "sparse_check.json"), "w") as f:
            json.dump(R, f, indent=1)

    G["T0_pins"] = {"pass": bool(all(versions.get(k) == v for k, v in PINS.items())), "wanted": PINS}
    if not G["T0_pins"]["pass"]:
        print("GATE T0_pins FAIL")
        save()
        return 1
    e = Z.mesh(N_STEPS)

    # T1: bitwise equality with the dense builder
    t1 = {}
    for M, l_fix in ((32, None), (64, None), (64, 0.5)):
        fam = Z.Family(M)
        t0 = time.time()
        Gm, cvec, E, rhs = fam.constraints(e, l_fix=l_fix)
        td = time.time() - t0
        t0 = time.time()
        Gs, cs, Es, rs = S.constraints_sparse(fam, e, l_fix=l_fix)
        ts = time.time() - t0
        eq_G = True
        for a in range(0, Gm.shape[0], 2000):       # in blocks: never two dense copies of the whole matrix
            eq_G &= bool(np.array_equal(Gs[a:a + 2000].toarray(), Gm[a:a + 2000]))
        ok = bool(Gs.shape == Gm.shape and eq_G and np.array_equal(cs, cvec) and Es.shape == E.shape
                  and np.array_equal(Es.toarray(), E) and np.array_equal(rs, rhs))
        key = "M%d_lfix%s" % (M, l_fix)
        t1[key] = {"pass": ok, "rows": int(Gm.shape[0]), "cols": int(Gm.shape[1]), "nnz": int(Gs.nnz),
                   "dense_seconds": td, "sparse_seconds": ts, "dense_mb": Gm.nbytes / 1e6,
                   "csr_mb": (Gs.data.nbytes + Gs.indices.nbytes + Gs.indptr.nbytes) / 1e6}
        print("CHECK T1 %s pass=%s rows=%d cols=%d nnz=%d dense_s=%.2f sparse_s=%.2f dense_mb=%.1f csr_mb=%.1f"
              % (key, ok, Gm.shape[0], Gm.shape[1], Gs.nnz, td, ts, t1[key]["dense_mb"], t1[key]["csr_mb"]),
              flush=True)
        del Gm, E, Gs, Es
    G["T1_dense_equal"] = {"pass": bool(all(v["pass"] for v in t1.values())), "cases": t1}
    save()

    # T2: row-by-row equality with the reference loops where the dense matrix is too big
    t2 = {}
    for M in (128, 256):
        fam = Z.Family(M)
        info = S.shape_info(fam, e)
        t0 = time.time()
        Gs, cs, Es, rs = S.constraints_sparse(fam, e)
        ts = time.time() - t0
        rss_build = rss_mb()
        t0 = time.time()
        cmp = S.compare_streaming(fam, e, Gs, cs, Es, rs)
        tc = time.time() - t0
        y = np.random.default_rng(M).standard_normal(Gs.shape[1])
        t0 = time.time()
        for _ in range(20):
            s = Gs @ y + cs
        tmv = (time.time() - t0) / 20.0
        t0 = time.time()
        n1 = S.row_norm1(Gs)
        tn = time.time() - t0
        key = "M%d" % M
        t2[key] = dict(cmp, rows=int(Gs.shape[0]), cols=int(Gs.shape[1]), nnz=int(Gs.nnz),
                       predicted=info, build_seconds=ts, compare_seconds=tc, matvec_seconds=tmv,
                       norm1_seconds=tn, norm1_max=float(np.max(n1)), slack_finite=bool(np.all(np.isfinite(s))),
                       csr_mb=(Gs.data.nbytes + Gs.indices.nbytes + Gs.indptr.nbytes) / 1e6,
                       peak_rss_mb_after_build=rss_build)
        t2[key]["pass"] = bool(cmp["pass"] and info["rows"] == Gs.shape[0] and Gs.nnz <= info["nnz_max"])
        print("CHECK T2 %s pass=%s rows=%d cols=%d nnz=%d bad_rows=%d build_s=%.2f compare_s=%.1f matvec_s=%.4f "
              "csr_mb=%.1f dense_mb_avoided=%.0f rss_mb=%.0f"
              % (key, t2[key]["pass"], Gs.shape[0], Gs.shape[1], Gs.nnz, cmp["bad_rows"], ts, tc, tmv,
                 t2[key]["csr_mb"], info["dense_mb"], rss_build), flush=True)
        del Gs, Es, s, n1
        save()
    G["T2_streaming_equal"] = {"pass": bool(all(v["pass"] for v in t2.values())), "cases": t2}
    save()

    # Measured: KKT residual, dense NNLS against sparse bounded least squares
    meas = R["measure"]
    try:
        M, em, Y32, Jf = load_body(args.results)
        fam32 = Z.Family(32)
        g = fam32.J_grad(Y32, em)[1].ravel()
        t0 = time.time()
        Gm, cvec, E, rhs = fam32.constraints(em)
        kd = Z.kkt_residual(g, Gm, cvec, E, Y32.ravel())
        tkd = time.time() - t0
        del Gm, E
        t0 = time.time()
        Gs, cs, Es, rs = S.constraints_sparse(fam32, em)
        ks, kinfo = S.kkt_residual_sparse(g, Gs, cs, Es, Y32.ravel())
        tks = time.time() - t0
        meas["kkt_M32"] = {"J": fam32.J(Y32, em), "J_file": Jf, "dense_nnls": kd, "dense_seconds": tkd,
                           "sparse_lsq": ks, "sparse_seconds": tks, "sparse_info": kinfo}
        print("MEASURE kkt M32 J=%.15f dense=%s (%.1f s) sparse=%s (%.1f s) active=%s status=%s nit=%s"
              % (meas["kkt_M32"]["J"], kd, tkd, ks, tks, kinfo.get("active_rows"), kinfo.get("status"),
                 kinfo.get("nit")), flush=True)
        save()
        fam64 = Z.Family(64)
        Y64 = fam64.embed_from(fam32, Y32)
        g64 = fam64.J_grad(Y64, em)[1].ravel()
        t0 = time.time()
        Gs, cs, Es, rs = S.constraints_sparse(fam64, em)
        ks64, kinfo64 = S.kkt_residual_sparse(g64, Gs, cs, Es, Y64.ravel())
        meas["kkt_M64_embedded"] = {"J": fam64.J(Y64, em), "sparse_lsq": ks64, "seconds": time.time() - t0,
                                    "sparse_info": kinfo64}
        print("MEASURE kkt M64_embedded J=%.15f sparse=%s (%.1f s) active=%s status=%s nit=%s"
              % (meas["kkt_M64_embedded"]["J"], ks64, meas["kkt_M64_embedded"]["seconds"],
                 kinfo64.get("active_rows"), kinfo64.get("status"), kinfo64.get("nit")), flush=True)
    except Exception as exc:  # reported, never hidden; the KKT part is a measurement, not a gate
        meas["kkt_error"] = repr(exc)
        print("MEASURE kkt error %r" % (exc,), flush=True)
    save()

    all_pass = bool(G["T0_pins"]["pass"] and G["T1_dense_equal"]["pass"] and G["T2_streaming_equal"]["pass"])
    G["all_pass"] = all_pass
    save()
    for name, gd in G.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % all_pass)
    print("SUMMARY %s" % json.dumps({"all_pass": all_pass, "seconds": round(time.time() - t_start, 1),
                                      "peak_rss_mb": round(rss_mb(), 1),
                                      "csr_mb_M256": round(t2.get("M256", {}).get("csr_mb", float("nan")), 1),
                                      "kkt_M32_dense": meas.get("kkt_M32", {}).get("dense_nnls"),
                                      "kkt_M32_sparse": meas.get("kkt_M32", {}).get("sparse_lsq")}))
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
