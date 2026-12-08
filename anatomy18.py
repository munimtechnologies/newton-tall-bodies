#!/usr/bin/env python3
# Copyright 2026 MV2, Munim, Inc.  Apache-2.0.
# Written by AI agents working in MV2's name; no human expert has checked it.
"""
arm 18a: anatomy of the record body under the splittings (A) and (C) of
NOTE-ARM17-SPLIT.md, with exact analytic controls, plus a numerical check of
Lemma W of NOTE-ARM18-WARP.md (time-warped segment hulls).

For a body with level-set support function h(theta, t), t in [0, 1], h(., 0) = 1,
speed v = -h_t and rho = h + h_thth (boundary length density per radian):

    J   = int int v^3 rho dtheta dt                    the resistance
    T1  = int int h v^3 dtheta dt                      first term of splitting (A)
    T2  = J - T1                                       = 3/2 int int v^2 d/dt (h_theta^2)
    top = -3/2 int v_1^2 (1 - |x_1|^2) dtheta          top term of splitting (C)
    HP  = 4 T1 + top                                   hull part of (C)
    AC  = J - HP                                       acceleration term of (C), claimed >= 0
    JF  = 27/64 int (1 - h_T^{4/3})^3 dtheta           per-direction Jensen floor of T1

Level sets are represented by their support values on K equally spaced normals;
rho is the edge-length vector of the circumscribed polygon (exact for polygons,
O(delta^2) for smooth parts, O(delta) at flat faces).  Bodies are either
conv(unit disk at z = 0, finite point set) ("PointBody", the record and the
cone / apex / segment-hull controls) or Minkowski time-warps
S_t = (1 - s(t)) D + s(t) [-l, l] x {0} ("WarpBody").

Usage:  python anatomy18.py --out OUTDIR [--body PATH_OR_URL] [--quick]
"""
import argparse
import hashlib
import json
import math
import os
import sys
import time
import urllib.request

import numpy as np

PI = math.pi
CERT_J = 2.13980345235297630          # certified record (GRADE-RUN8.md)
BODY_URL = ("https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/"
            "main/results3/newton-lz-v1/runs/lz-free-s0.json")
APEX_A = 0.4
WARP_L = 0.45
CONTROL_GRID = (8192, 2000)
RECORD_GRIDS = [(8192, 2000), (32768, 8000)]
QUICK_GRID = (1024, 400)


# ----------------------------------------------------------------------------
# closed forms: centred segment hull B_l, apex (a, 0, 1), time warps
# ----------------------------------------------------------------------------
def I1(l):
    """int_0^{2pi} (1 - l|cos th|)^3 dth."""
    return 2 * PI - 12 * l + 3 * PI * l * l - (8.0 / 3.0) * l ** 3


def hull_J(l):
    return PI - 4 * l + 1.5 * PI * l * l - (4.0 / 3.0) * l ** 3


def hull_T1(l):
    return PI - 4 * l + (8.0 / 3.0) * l ** 3 - (3 * PI / 8) * l ** 4


def hull_T2(l):
    return 1.5 * PI * l * l - 4 * l ** 3 + (3 * PI / 8) * l ** 4


def hull_top(l):
    return -1.5 * (1 - l * l) * (2 * PI - 8 * l + PI * l * l)


def apex_J(a):
    return PI * (1 + 1.5 * a * a)


def apex_T1(a):
    return PI - (3 * PI / 8) * a ** 4


def apex_T2(a):
    return 1.5 * PI * a * a + (3 * PI / 8) * a ** 4


def l_hull():
    """Minimiser of hull_J on [0, 1]."""
    return (3 * PI - math.sqrt(9 * PI * PI - 64)) / 8


def l_star():
    """Root of 4 l = I1(l): below it the optimal time warp is convex."""
    lo, hi = 0.3, 0.8
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 4 * mid - I1(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def warp_M(l):
    """Mean of u^{1/3} over the interval between 4l and I1(l); its cube is the
    minimum of J over all monotone time warps of B_l (Lemma W (i))."""
    x, y = 4.0 * l, I1(l)
    if abs(x - y) < 1e-12:
        return (0.5 * (x + y)) ** (1.0 / 3.0)
    return 0.75 * (x ** (4.0 / 3.0) - y ** (4.0 / 3.0)) / (x - y)


def warp_Jstar(l):
    """Minimum of J over CONVEX time warps of B_l (Lemma W (ii)-(iii))."""
    if 4 * l >= I1(l):
        return hull_J(l)
    return warp_M(l) ** 3


def warp_s(l, t):
    """The optimal warp for l < l_star: returns (s(t), s'(t))."""
    a = I1(l)
    b = 4.0 * l - a
    t = np.asarray(t, float)
    x43 = (4.0 * l) ** (4.0 / 3.0)
    a43 = a ** (4.0 / 3.0)
    g = (a43 + t * (x43 - a43)) ** 0.75          # = a + b s(t)
    s = (g - a) / b
    C = 0.75 * (x43 - a43) / b
    sp = C * g ** (-1.0 / 3.0)
    return s, sp


# ----------------------------------------------------------------------------
# bodies
# ----------------------------------------------------------------------------
def images_d2(params):
    """Expand (rho, phi, z) rows under the dihedral group D2, as gap_anatomy.py does."""
    out = []
    for rho, phi, z in np.asarray(params, float).reshape(-1, 3):
        for m in range(2):
            for sgn in (1.0, -1.0):
                a = sgn * phi + PI * m
                p = (rho * math.cos(a), rho * math.sin(a), z)
                dup = False
                for q in out:
                    if max(abs(p[i] - q[i]) for i in range(3)) <= 1e-11:
                        dup = True
                        break
                if not dup:
                    out.append(p)
    return np.array(out, float).reshape(-1, 3)


def upper_hull(Z, s):
    """Upper concave envelope of the points (Z[i], s[i]), Z strictly increasing."""
    hz, hs = [], []
    for z, v in zip(Z, s):
        while len(hz) >= 2:
            x1, y1, x2, y2 = hz[-2], hs[-2], hz[-1], hs[-1]
            if (x2 - x1) * (v - y1) - (y2 - y1) * (z - x1) >= 0.0:
                hz.pop()
                hs.pop()
            else:
                break
        hz.append(float(z))
        hs.append(float(v))
    return np.array(hz), np.array(hs)


class PointBody:
    """conv(unit disk at z = 0, points).  Points: N x 3 (x, y, z), 0 < z <= 1, max z = 1."""

    def __init__(self, pts):
        pts = np.asarray(pts, float).reshape(-1, 3)
        order = np.argsort(pts[:, 2], kind="stable")
        pts = pts[order]
        self.pts = pts
        self.xy = pts[:, :2]
        self.z = pts[:, 2]
        gaps = np.diff(self.z) > 1e-12
        self.starts = np.concatenate([[0], np.nonzero(gaps)[0] + 1]).astype(int)
        self.Zg = self.z[self.starts]
        self.zmax = float(self.z[-1])
        self.top_xy = pts[np.abs(pts[:, 2] - self.zmax) <= 1e-12][:, :2]

    def support(self, th, t):
        th = np.asarray(th, float)
        N = np.stack([np.cos(th), np.sin(th)], axis=0)         # 2 x C
        S = self.xy @ N                                         # n x C
        Sg = np.maximum.reduceat(S, self.starts, axis=0)        # G x C
        Z = np.concatenate([[0.0], self.Zg])
        C, Nt = th.size, t.size
        H = np.empty((C, Nt))
        V = np.empty((C, Nt))
        v0 = np.empty(C)
        v1 = np.empty(C)
        for c in range(C):
            s = np.concatenate([[1.0], Sg[:, c]])
            hz, hs = upper_hull(Z, s)
            slopes = np.diff(hs) / np.diff(hz)
            seg = np.searchsorted(hz, t, side="right") - 1
            seg = np.clip(seg, 0, slopes.size - 1)
            H[c] = hs[seg] + slopes[seg] * (t - hz[seg])
            V[c] = -slopes[seg]
            v0[c] = -slopes[0]
            v1[c] = -slopes[-1]
        St = self.top_xy @ N                                    # m x C
        k = np.argmax(St, axis=0)
        hT = St[k, np.arange(C)]
        x1sq = np.sum(self.top_xy[k] ** 2, axis=1)
        return H, V, v0, v1, hT, x1sq


class WarpBody:
    """S_t = (1 - s(t)) D + s(t) [-l, l] x {0}, s convex, s(0) = 0, s(1) = 1."""

    def __init__(self, l, s_fn):
        self.l = float(l)
        self.s_fn = s_fn

    def support(self, th, t):
        th = np.asarray(th, float)
        Vth = 1.0 - self.l * np.abs(np.cos(th))
        s, sp = self.s_fn(np.asarray(t, float))
        _, sp0 = self.s_fn(np.array([0.0]))
        _, sp1 = self.s_fn(np.array([1.0]))
        H = 1.0 - s[None, :] * Vth[:, None]
        V = sp[None, :] * Vth[:, None]
        v0 = float(sp0[0]) * Vth
        v1 = float(sp1[0]) * Vth
        hT = self.l * np.abs(np.cos(th))
        x1sq = np.full(th.shape, self.l * self.l)
        return H, V, v0, v1, hT, x1sq


def hull_warp(t):
    t = np.asarray(t, float)
    return t, np.ones_like(t)


def cone_body():
    return PointBody([[0.0, 0.0, 1.0]])


def apex_body(a):
    return PointBody([[a, 0.0, 1.0]])


def segment_hull_body(l):
    return PointBody([[l, 0.0, 1.0], [-l, 0.0, 1.0]])


# ----------------------------------------------------------------------------
# analysis on a (K, Nt) grid
# ----------------------------------------------------------------------------
def analyze(body, K, Nt, chunk=256):
    delta = 2.0 * PI / K
    cd, sd = math.cos(delta), math.sin(delta)
    t = (np.arange(Nt) + 0.5) / Nt
    dt = 1.0 / Nt
    P = np.zeros(Nt)
    A = np.zeros(Nt)
    S1 = np.zeros(Nt)
    S3 = np.zeros(Nt)
    T1l = np.zeros(Nt)
    Jdir = np.zeros(K)
    T1dir = np.zeros(K)
    v0a = np.zeros(K)
    v1a = np.zeros(K)
    hTa = np.zeros(K)
    x1a = np.zeros(K)
    min_ell = float("inf")
    for k0 in range(0, K, chunk):
        k1 = min(K, k0 + chunk)
        th = 2.0 * PI * np.arange(k0 - 1, k1 + 1) / K          # with one halo each side
        H, V, v0, v1, hT, x1sq = body.support(th, t)
        ell = (H[:-2] + H[2:] - 2.0 * cd * H[1:-1]) / sd       # edge lengths, (C, Nt)
        min_ell = min(min_ell, float(ell.min()))
        Hi = H[1:-1]
        Vi = V[1:-1]
        V3 = Vi ** 3
        P += ell.sum(axis=0)
        A += 0.5 * (Hi * ell).sum(axis=0)
        S1 += (Vi * ell).sum(axis=0)
        S3 += (V3 * ell).sum(axis=0)
        T1l += (Hi * V3).sum(axis=0) * delta
        Jdir[k0:k1] = (V3 * ell).sum(axis=1) * dt
        T1dir[k0:k1] = (Hi * V3).sum(axis=1) * dt
        v0a[k0:k1] = v0[1:-1]
        v1a[k0:k1] = v1[1:-1]
        hTa[k0:k1] = hT[1:-1]
        x1a[k0:k1] = x1sq[1:-1]

    J = float(S3.sum() * dt)
    T1 = float(T1l.sum() * dt)
    T2 = J - T1
    top = float(-1.5 * np.sum(v1a ** 2 * (1.0 - x1a)) * delta)
    HP = 4.0 * T1 + top
    AC = J - HP
    w_int = float(S1.sum() * dt)
    with np.errstate(divide="ignore", invalid="ignore"):
        Hl = np.where(P > 0, S1 ** 3 / np.where(P > 0, P, 1.0) ** 2, 0.0)
    hoelder = float(Hl.sum() * dt)
    okT = bool(np.all(hTa >= -1e-12))
    JFdir = (27.0 / 64.0) * (1.0 - np.clip(hTa, 0.0, None) ** (4.0 / 3.0)) ** 3
    JF = float(JFdir.sum() * delta) if okT else float("nan")
    with np.errstate(divide="ignore", invalid="ignore"):
        acc = np.where(v0a > 1e-12, v1a / np.where(v0a > 1e-12, v0a, 1.0), np.nan)
    valid = ~np.isnan(acc)
    theta = 2.0 * PI * np.arange(K) / K
    phi = np.abs(np.mod(theta + PI / 2, PI) - PI / 2)         # angle to the x axis, [0, pi/2]
    edges = np.deg2rad([0.0, 15.0, 45.0, 75.0, 90.001])
    sectors = [float(Jdir[(phi >= edges[i]) & (phi < edges[i + 1])].sum()) for i in range(4)]

    def at(angle):
        return int(round(angle / delta)) % K

    stepk = max(1, K // 360)
    stept = max(1, Nt // 100)
    res = {
        "K": K, "Nt": Nt, "J": J, "T1": T1, "T2": T2, "top": top, "HP": HP, "AC": AC,
        "JF": JF, "hoelder": hoelder, "w_int": w_int, "min_ell": min_ell,
        "sector_edges_deg": [0, 15, 45, 75, 90], "sectors_J": sectors,
        "acc_at": {"0": float(acc[at(0.0)]), "pi4": float(acc[at(PI / 4)]),
                   "pi2": float(acc[at(PI / 2)])},
        "acc_frac_gt_1p05": float(np.mean(acc[valid] > 1.05)) if valid.any() else float("nan"),
        "acc_quantiles_10_50_90": ([float(q) for q in np.quantile(acc[valid], [0.1, 0.5, 0.9])]
                                   if valid.any() else [float("nan")] * 3),
        "T1_minus_JF_dir_min": float(np.min(T1dir - JFdir)) if okT else float("nan"),
        "directions": {
            "theta_deg": [float(x) for x in np.rad2deg(theta[::stepk])],
            "J_density": [float(x) for x in (Jdir / delta)[::stepk]],
            "T1_dir": [float(x) for x in T1dir[::stepk]],
            "JF_dir": [float(x) for x in JFdir[::stepk]],
            "acc": [None if np.isnan(x) else float(x) for x in acc[::stepk]],
            "v0": [float(x) for x in v0a[::stepk]],
            "v1": [float(x) for x in v1a[::stepk]],
            "hT": [float(x) for x in hTa[::stepk]],
        },
        "levels": {
            "t": [float(x) for x in t[::stept]],
            "P": [float(x) for x in P[::stept]],
            "A": [float(x) for x in A[::stept]],
            "w": [float(x) for x in S1[::stept]],
            "F": [float(x) for x in S3[::stept]],
            "T1_level": [float(x) for x in T1l[::stept]],
        },
    }
    return res


# ----------------------------------------------------------------------------
# job
# ----------------------------------------------------------------------------
def load_body(src, out_dir):
    err = None
    raw = None
    if src.startswith("http://") or src.startswith("https://"):
        for i in range(3):
            try:
                with urllib.request.urlopen(src, timeout=60) as r:
                    raw = r.read()
                break
            except Exception as e:      # noqa: BLE001
                err = e
                time.sleep(10 * (i + 1))
        if raw is None:
            raise RuntimeError("download failed: %r" % (err,))
    else:
        with open(src, "rb") as f:
            raw = f.read()
    with open(os.path.join(out_dir, "lz-free-s0.json"), "wb") as f:
        f.write(raw)
    return json.loads(raw.decode("utf-8")), hashlib.sha256(raw).hexdigest()


def close(a, b, tol):
    return abs(a - b) <= tol


def lemma_w_table():
    ls = np.linspace(0.0, 1.0, 2001)
    Jst = np.array([warp_Jstar(l) for l in ls])
    hJ = np.array([hull_J(l) for l in ls])
    lst, lh = l_star(), l_hull()
    i = int(np.argmin(Jst))
    return {
        "l_star": lst, "l_hull": lh, "J_hull_at_l_hull": hull_J(lh),
        "M_cubed_at_l_star": warp_M(lst) ** 3, "J_hull_at_l_star": hull_J(lst),
        "grid_argmin_l": float(ls[i]), "grid_min_Jstar": float(Jst[i]),
        "max_Jstar_minus_hullJ": float(np.max(Jst - hJ)),
        "min_Jstar_below_lstar": float(np.min(Jst[ls < lst])),
        "max_gain_below_lstar": float(np.max((hJ - Jst)[ls < lst])),
        "table": [{"l": float(l), "J_star": float(a), "J_hull": float(b)}
                  for l, a, b in zip(ls[::50], Jst[::50], hJ[::50])],
    }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--body", default=BODY_URL)
    ap.add_argument("--quick", action="store_true", help="small grids (smoke test only)")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t_start = time.time()
    control_grid = QUICK_GRID if args.quick else CONTROL_GRID
    record_grids = [QUICK_GRID] if args.quick else RECORD_GRIDS

    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
    d, sha = load_body(args.body, args.out)
    pts = images_d2(d["best_params"])
    n_img = int(pts.shape[0])
    zmax = float(pts[:, 2].max())
    top = pts[np.abs(pts[:, 2] - zmax) <= 1e-12]
    l_rec = float(np.max(np.hypot(top[:, 0], top[:, 1])))
    top_is_segment = (top.shape[0] == 2 and np.all(np.abs(top[:, 1]) <= 1e-9)
                      and abs(abs(top[0, 0]) - abs(top[1, 0])) <= 1e-9
                      and top[0, 0] * top[1, 0] < 0)
    print("BODY images=%d zmax=%.12f l_rec=%.9f top_is_segment=%s sha256=%s best_value=%r"
          % (n_img, zmax, l_rec, top_is_segment, sha, d.get("best_value")), flush=True)

    gates = []

    def gate(gid, ok, detail):
        gates.append({"id": gid, "pass": bool(ok), "detail": detail})
        print("GATE %s %s %s" % (gid, "PASS" if ok else "FAIL", detail), flush=True)

    gate("G6", n_img == 150 and abs(zmax - 1.0) <= 1e-9 and top_is_segment,
         "images=%d zmax=%.12f top_is_segment=%s l_rec=%.9f" % (n_img, zmax, top_is_segment, l_rec))

    # ---- controls -------------------------------------------------------
    lh = l_hull()
    a = APEX_A
    controls = {
        "cone": (cone_body(), {"J": PI, "T1": PI, "T2": 0.0, "AC": 0.0, "top": -3 * PI}, 2e-3),
        "apex_0.4": (apex_body(a), {"J": apex_J(a), "T1": apex_T1(a), "T2": apex_T2(a), "AC": 0.0,
                                    "top": -1.5 * (1 - a * a) * (2 * PI + PI * a * a)}, 2e-3),
        "hull_0.3": (segment_hull_body(0.3), {"J": hull_J(0.3), "T1": hull_T1(0.3),
                                              "T2": hull_T2(0.3), "AC": 0.0, "top": hull_top(0.3)}, 5e-3),
        "hull_lh": (segment_hull_body(lh), {"J": hull_J(lh), "T1": hull_T1(lh),
                                            "T2": hull_T2(lh), "AC": 0.0, "top": hull_top(lh)}, 5e-3),
        "hull_1": (segment_hull_body(1.0), {"J": hull_J(1.0), "T1": hull_T1(1.0),
                                            "T2": hull_T2(1.0), "AC": 0.0, "top": hull_top(1.0)}, 5e-3),
        "hull_lrec": (segment_hull_body(l_rec), {"J": hull_J(l_rec), "T1": hull_T1(l_rec),
                                                 "T2": hull_T2(l_rec), "AC": 0.0,
                                                 "top": hull_top(l_rec)}, 5e-3),
        "warp_0.45": (WarpBody(WARP_L, lambda tt: warp_s(WARP_L, tt)),
                      {"J": warp_M(WARP_L) ** 3}, 5e-3),
    }
    out_controls = {}
    all_ok = True
    for name, (body, expect, tol) in controls.items():
        t0 = time.time()
        r = analyze(body, *control_grid)
        r["expected"] = expect
        r["seconds"] = time.time() - t0
        out_controls[name] = r
        ok = all(close(r[k], v, tol) for k, v in expect.items())
        print("CONTROL %-10s K=%d Nt=%d J=%.6f T1=%.6f T2=%.6f HP=%.6f AC=%.6f top=%.6f JF=%s ok=%s (%.1fs)"
              % (name, r["K"], r["Nt"], r["J"], r["T1"], r["T2"], r["HP"], r["AC"], r["top"],
                 ("%.6f" % r["JF"]) if not math.isnan(r["JF"]) else "nan", ok, r["seconds"]), flush=True)
        if name != "warp_0.45":
            all_ok &= ok
    gate("G3", all_ok, "cone/apex/hull controls within tolerance")
    rw = out_controls["warp_0.45"]
    gate("G4", close(rw["J"], warp_M(WARP_L) ** 3, 5e-3) and rw["J"] <= hull_J(WARP_L) - 3e-3,
         "warp J=%.6f M^3=%.6f hull=%.6f" % (rw["J"], warp_M(WARP_L) ** 3, hull_J(WARP_L)))

    # ---- Lemma W table ---------------------------------------------------
    lw = lemma_w_table()
    g5 = (lw["max_Jstar_minus_hullJ"] <= 1e-12
          and lw["min_Jstar_below_lstar"] > lw["J_hull_at_l_hull"] + 1e-4
          and abs(lw["M_cubed_at_l_star"] - lw["J_hull_at_l_star"]) <= 1e-9
          and abs(lw["grid_argmin_l"] - lw["l_hull"]) <= 1e-3
          and abs(lw["grid_min_Jstar"] - lw["J_hull_at_l_hull"]) <= 1e-5)
    gate("G5", g5, "l*=%.6f l_h=%.6f min J*=%.6f at l=%.4f; J(B_lh)=%.6f; max gain below l*=%.3e"
         % (lw["l_star"], lw["l_hull"], lw["grid_min_Jstar"], lw["grid_argmin_l"],
            lw["J_hull_at_l_hull"], lw["max_gain_below_lstar"]))

    # ---- record ----------------------------------------------------------
    record = PointBody(pts)
    out_record = []
    for K, Nt in record_grids:
        t0 = time.time()
        r = analyze(record, K, Nt)
        r["seconds"] = time.time() - t0
        out_record.append(r)
        print("RECORD K=%d Nt=%d J=%.9f T1=%.6f T2=%.6f HP=%.6f AC=%.6f top=%.6f JF=%.6f hoelder=%.6f w_int=%.6f min_ell=%.2e (%.1fs)"
              % (K, Nt, r["J"], r["T1"], r["T2"], r["HP"], r["AC"], r["top"], r["JF"], r["hoelder"],
                 r["w_int"], r["min_ell"], r["seconds"]), flush=True)
        print("RECORD sectors(0-15,15-45,45-75,75-90 deg)=%s acc_at=%s acc_frac>1.05=%.3f acc_q=%s"
              % (["%.6f" % x for x in r["sectors_J"]], {k: "%.4f" % v for k, v in r["acc_at"].items()},
                 r["acc_frac_gt_1p05"], ["%.4f" % x for x in r["acc_quantiles_10_50_90"]]), flush=True)
    fine, coarse = out_record[-1], out_record[0]
    gate("G1", close(fine["J"], CERT_J, 1e-3), "J_fine=%.9f CERT=%.9f" % (fine["J"], CERT_J))
    gate("G2", close(fine["J"], coarse["J"], 2e-3) and close(fine["AC"], coarse["AC"], 5e-3),
         "J coarse/fine %.6f/%.6f AC %.6f/%.6f" % (coarse["J"], fine["J"], coarse["AC"], fine["AC"]))
    gate("G7", all(close(r["w_int"], PI, 5e-4) and r["min_ell"] >= -1e-9 for r in out_record),
         "w_int=%s min_ell=%s" % (["%.6f" % r["w_int"] for r in out_record],
                                  ["%.2e" % r["min_ell"] for r in out_record]))
    gate("G8", all(r["AC"] >= -2e-3 for r in out_record), "AC=%s" % ["%.6f" % r["AC"] for r in out_record])

    # ---- predictions (recorded in PREREG-ARM18A.md before the run) --------
    hc = out_controls["hull_lrec"]
    saving = hull_J(l_rec) - fine["J"]
    sector_saving = [hc["sectors_J"][i] - fine["sectors_J"][i] for i in range(4)]
    far_share = (sector_saving[2] + sector_saving[3]) / saving if saving != 0 else float("nan")
    preds = {
        "D1": {"claim": "0.01 <= AC_rec <= 0.5", "value": fine["AC"],
               "held": 0.01 <= fine["AC"] <= 0.5},
        "D2": {"claim": "T1_rec <= hull_T1(l_rec) - 0.01", "value": fine["T1"] - hull_T1(l_rec),
               "held": fine["T1"] <= hull_T1(l_rec) - 0.01},
        "D3": {"claim": "T2_rec >= hull_T2(l_rec)  (conjecture C-T2 survives on the record)",
               "value": fine["T2"] - hull_T2(l_rec), "held": fine["T2"] >= hull_T2(l_rec)},
        "D4": {"claim": "hull_J(l_rec) - J_rec within 0.001 of 0.009674, and > 1/2 of that saving "
                        "comes from directions > 45 deg from the segment axis",
               "value": {"saving": saving, "sector_saving": sector_saving, "far_share": far_share},
               "held": bool(abs(saving - 0.009674) <= 1e-3 and far_share > 0.5)},
        "D5": {"claim": "acc(pi/2) in [1.2, 4], acc(0) in [1.0, 4], frac(acc > 1.05) >= 0.8",
               "value": {"acc_at": fine["acc_at"], "frac": fine["acc_frac_gt_1p05"]},
               "held": bool(1.2 <= fine["acc_at"]["pi2"] <= 4 and 1.0 <= fine["acc_at"]["0"] <= 4
                            and fine["acc_frac_gt_1p05"] >= 0.8)},
        "D6": {"claim": "JF(l_rec) in [1.08, 1.26] and T1_rec - JF >= 0.05",
               "value": {"JF": fine["JF"], "T1_minus_JF": fine["T1"] - fine["JF"]},
               "held": bool(1.08 <= fine["JF"] <= 1.26 and fine["T1"] - fine["JF"] >= 0.05)},
        "D7": {"claim": "AC(warp 0.45) > 1e-3", "value": rw["AC"], "held": bool(rw["AC"] > 1e-3)},
    }
    for k, v in preds.items():
        print("PRED %s %s value=%s" % (k, "HELD" if v["held"] else "FAILED", v["value"]), flush=True)

    out = {
        "arm": "18a", "cert_J": CERT_J, "body_source": args.body, "body_sha256": sha,
        "n_images": n_img, "zmax": zmax, "l_rec": l_rec, "top_is_segment": bool(top_is_segment),
        "hull_at_l_rec": {"J": hull_J(l_rec), "T1": hull_T1(l_rec), "T2": hull_T2(l_rec),
                          "top": hull_top(l_rec)},
        "controls": out_controls, "lemma_w": lw, "record": out_record,
        "gates": gates, "predictions": preds, "quick": bool(args.quick),
        "seconds": time.time() - t_start, "numpy": np.__version__, "python": sys.version,
    }
    with open(os.path.join(args.out, "anatomy18_results.json"), "w") as f:
        json.dump(out, f, indent=1)
    n_fail = sum(1 for g in gates if not g["pass"])
    print("SUMMARY gates_failed=%d J_rec=%.9f T1=%.6f T2=%.6f HP=%.6f AC=%.6f JF=%.6f hull_J=%.6f hull_T1=%.6f hull_T2=%.6f seconds=%.0f"
          % (n_fail, fine["J"], fine["T1"], fine["T2"], fine["HP"], fine["AC"], fine["JF"],
             hull_J(l_rec), hull_T1(l_rec), hull_T2(l_rec), out["seconds"]), flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
