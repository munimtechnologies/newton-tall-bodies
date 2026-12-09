#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name;
# desk-checked only (no shell in the run that wrote it); no human expert has checked it.
"""Arm 21a: how low can the water-filling charge W go? (PREREG-ARM21A.md, NOTE-ARM21-CEILING.md)

For a body with level sets S_t, boundary measure rho_t (edge length per normal), front speed v = -h_t and
g = (1 - h) / t (the average speed so far, g <= v because h is concave in t with h(., 0) = 1), the
water-filling charge of a level is

    W(t) = min { int u^3 rho_t : u >= g, int u rho_t = w(t) },   w(t) = int v rho_t = -A'(t),

with minimiser u = max(g, lambda). W(t) <= F(t) = int v^3 rho_t (take u = v), so int W dt <= J for every body,
and W = F on every segment hull. Any lower bound for J that is proved by bounding int W from below can be at
most inf over all bodies of int W. This programme measures that infimum from above, over the zonoid-schedule
bodies of arm 20a (zonoid20.py, fetched from release v0.9.19): a small value caps every W-based floor.

Discretisation: on each mesh step the speeds are constant (piecewise-linear schedules); rho, h and g are taken
at the step midpoint; the circle part of rho uses the Gauss nodes of zonoid20.Family as point masses, the
segment sides are exact point masses. Then W_n <= F_n holds exactly at every step of an admissible body, and
sum dt F_n is zonoid20's exact J.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

import zonoid20 as Z

PI = math.pi


def waterfill(g, m, w):
    """Exact lambda >= 0 with sum max(g, lambda) m = w, for g >= 0, m >= 0. If sum g m >= w already, lambda = 0
    (then u = g). Returns lambda."""
    order = np.argsort(g, kind="mergesort")
    gs = g[order]
    ms = m[order]
    f0 = float(np.sum(gs * ms))
    if f0 >= w:
        return 0.0
    S = np.cumsum(ms)
    gm = gs * ms
    R = float(np.sum(gm)) - np.cumsum(gm)              # sum over i > j
    fj = gs * S + R                                     # f(lambda = gs[j]), nondecreasing in j
    j = int(np.searchsorted(fj, w))
    if j >= len(gs):
        return float(w / S[-1]) if S[-1] > 0 else float(gs[-1])
    if j == 0:
        return float(gs[0])
    lo, hi = float(gs[j - 1]), float(gs[j])
    if S[j - 1] <= 0.0:
        return lo
    lam = (w - float(R[j - 1])) / float(S[j - 1])
    return min(max(lam, lo), hi)


class WCharge:
    """Level-by-level W, F, H, SC for zonoid-schedule bodies, with the exact gradient of int W."""

    def __init__(self, fam):
        self.fam = fam

    def parts(self, Y, e):
        fam = self.fam
        dt, end, mid = fam._state(Y, e)
        tm = e[:-1] + 0.5 * dt
        Vq = fam.Phi @ Y                                # (Q, N)
        Vf = fam.Psi @ Y                                # (C, N)
        gq = np.maximum(fam.Phi @ mid, 0.0) / tm[None, :]
        gf = np.maximum(fam.Psi @ mid, 0.0) / tm[None, :]
        mq = np.maximum(fam.w2[:, None] * (1.0 - mid[0])[None, :], 0.0)
        mf = np.maximum(4.0 * fam.mult[:, None] * mid[1:], 0.0)
        G = np.vstack([gq, gf])
        V = np.vstack([Vq, Vf])
        Mm = np.vstack([mq, mf])
        N = Y.shape[1]
        lam = np.zeros(N)
        w = np.sum(V * Mm, axis=0)
        for n in range(N):
            lam[n] = waterfill(G[:, n], Mm[:, n], float(w[n]))
        U = np.maximum(G, lam[None, :])
        W = np.sum(U ** 3 * Mm, axis=0)
        F = np.sum(V ** 3 * Mm, axis=0)
        P = np.sum(Mm, axis=0)
        H = np.where(P > 0, w ** 3 / np.where(P > 0, P, 1.0) ** 2, 0.0)
        SC = np.sum(G ** 3 * Mm, axis=0)
        return {"dt": dt, "tm": tm, "mid": mid, "G": G, "V": V, "M": Mm, "U": U, "lam": lam, "w": w,
                "W": W, "F": F, "H": H, "SC": SC, "P": P, "Q": Vq.shape[0]}

    def totals(self, Y, e):
        d = self.parts(Y, e)
        dt = d["dt"]
        return {k: float(np.sum(dt * d[k])) for k in ("W", "F", "H", "SC")}

    def IW(self, Y, e):
        d = self.parts(Y, e)
        return float(np.sum(d["dt"] * d["W"]))

    def IW_grad(self, Y, e):
        """int W dt and its gradient in the slopes Y. Envelope formula (NOTE-ARM21 s2):
        dW = sum (u^3 - 3 lam^2 u + 3 lam^2 v) dm + 3 lam^2 sum m dv + sum_{g > lam} 3 (g^2 - lam^2) m dg."""
        fam = self.fam
        d = self.parts(Y, e)
        dt, tm, Q = d["dt"], d["tm"], d["Q"]
        lam2 = d["lam"][None, :] ** 2
        U, V, G, Mm = d["U"], d["V"], d["G"], d["M"]
        coef = U ** 3 - 3.0 * lam2 * U + 3.0 * lam2 * V
        a = np.where(G > d["lam"][None, :], 3.0 * (G ** 2 - lam2) * Mm, 0.0)
        # masses are clipped at 0 in parts(); on admissible bodies they are >= 0 and the clip is inactive
        Gmid = np.zeros_like(Y)
        Gmid[0] = -(fam.w2 @ coef[:Q])
        Gmid[1:] = 4.0 * fam.mult[:, None] * coef[Q:]
        Gmid += (fam.Phi.T @ a[:Q] + fam.Psi.T @ a[Q:]) / tm[None, :]
        direct = 3.0 * lam2 * (fam.Phi.T @ Mm[:Q] + fam.Psi.T @ Mm[Q:])
        Wd = Gmid * dt[None, :]                            # dt_n * dW_n / dmid_n
        suf = np.cumsum(Wd[:, ::-1], axis=1)[:, ::-1] - Wd  # sum over n > j
        grad = dt[None, :] * direct + dt[None, :] * suf + 0.5 * dt[None, :] * Wd
        return float(np.sum(dt * d["W"])), grad


def optimise_W(fam, e, starts, maxiter=400, label=""):
    from scipy.optimize import minimize
    wc = WCharge(fam)
    N = len(e) - 1
    shp = (fam.C + 1, N)
    Gm, cvec, E, rhs = fam.constraints(e)
    cons = [{"type": "ineq", "fun": lambda y: Gm @ y + cvec, "jac": lambda y: Gm},
            {"type": "eq", "fun": lambda y: E @ y - rhs, "jac": lambda y: E}]

    def fg(y):
        val, g = wc.IW_grad(y.reshape(shp), e)
        return val, g.ravel()

    best, runs = None, []
    for name, Y0 in starts:
        t0 = time.time()
        y0 = np.asarray(Y0, float).ravel()
        cand = []
        if fam.admissibility(Y0, e) >= -1e-8:
            cand.append((wc.IW(Y0, e), y0, "start"))
        rec = {"start": name, "IW_start": wc.IW(Y0, e), "start_slack": fam.admissibility(Y0, e)}
        try:
            res = minimize(fg, y0, jac=True, method="SLSQP", constraints=cons,
                           options={"maxiter": maxiter, "ftol": 1e-12})
            y = np.asarray(res.x, float)
            val = wc.IW(y.reshape(shp), e)
            slack = fam.admissibility(y.reshape(shp), e)
            rec.update({"IW": val, "slack": slack, "status": int(res.status), "nit": int(res.nit),
                        "message": str(res.message)})
            if slack >= -1e-8 and math.isfinite(val):
                cand.append((val, y, "slsqp"))
        except Exception as exc:  # reported, never hidden
            rec["error"] = repr(exc)
        rec["seconds"] = time.time() - t0
        runs.append(rec)
        print("RUN %s start=%s IW_start=%.9f IW=%s slack=%s nit=%s status=%s seconds=%.1f"
              % (label, name, rec["IW_start"], rec.get("IW"), rec.get("slack"), rec.get("nit"),
                 rec.get("status"), rec["seconds"]), flush=True)
        for val, yc, how in cand:
            if best is None or val < best["IW"]:
                best = {"IW": val, "y": yc.copy(), "start": name, "how": how}
    if best is not None:
        Y = best["y"].reshape(shp)
        tot = wc.totals(Y, e)
        dt = np.diff(e)
        best.update({"Y": Y, "J": fam.J(Y, e), "F": tot["F"], "H": tot["H"], "SC": tot["SC"],
                     "slack": fam.admissibility(Y, e), "l": float(np.sum(Y[1] * dt)),
                     "accel_0": fam.accel(Y, 0.0), "accel_90": fam.accel(Y, PI / 2)})
    return best, runs


def body_out(fam, e, b):
    if b is None:
        return None
    out = {k: b[k] for k in ("IW", "J", "F", "H", "SC", "slack", "l", "accel_0", "accel_90", "start", "how")}
    out.update({"M": fam.M, "N": len(e) - 1, "mesh": e.tolist(), "slopes": b["Y"].tolist()})
    return out


def run(out_dir, budget_minutes=100.0, N=40, seed=21):
    t_start = time.time()
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    R = {"arm": "21a", "N": N, "gates": {}, "measure": {}, "pred": {}, "J_hull_min": Z.J_HULL_MIN,
         "record": Z.RECORD, "zonoid20_file": getattr(Z, "__file__", "")}
    gates = R["gates"]

    def save():
        R["seconds"] = time.time() - t_start
        with open(os.path.join(out_dir, "arm21a_results.json"), "w") as f:
            json.dump(R, f, indent=1)

    e = Z.mesh(N)
    dt = np.diff(e)

    # G1: W = F = J exactly on segment hulls, in symmetric and non-symmetric families
    g1, ok1 = {}, True
    for M, sym, cls in ((1, True, 0), (2, True, 1), (4, True, 0), (3, False, 2)):
        fam = Z.Family(M, symmetric=sym)
        wc = WCharge(fam)
        for l in (0.3, Z.L_HULL, 0.8):
            Y = np.zeros((fam.C + 1, N))
            Y[0] = 1.0
            Y[1 + cls] = l
            tot = wc.totals(Y, e)
            Jh = Z.hull_parts(l)[2]
            good = abs(tot["W"] - Jh) < 1e-10 and abs(tot["F"] - Jh) < 1e-10 and abs(fam.J(Y, e) - Jh) < 1e-10
            g1["hull_M%d_sym%d_class%d_l%.4f" % (M, sym, cls, l)] = {"IW": tot["W"], "IF": tot["F"], "J": Jh,
                                                                     "pass": bool(good)}
            ok1 &= bool(good)
    # radial bodies: W = F = J
    fam1 = Z.Family(1)
    A = np.sort(0.5 + rng.random(N))
    A = A / float(np.sum(A * dt))
    Yr = np.vstack([A, np.zeros(N)])
    tot = WCharge(fam1).totals(Yr, e)
    good = abs(tot["W"] - fam1.J(Yr, e)) < 1e-10 and abs(tot["F"] - fam1.J(Yr, e)) < 1e-10
    g1["radial"] = {"IW": tot["W"], "J": fam1.J(Yr, e), "pass": bool(good)}
    ok1 &= bool(good)
    gates["G1_exact_cases"] = {"pass": bool(ok1), "cases": g1}

    # G2: on admissible random bodies, per step H <= W, SC <= W, W <= F, v >= g, sum u m = w, int F = J
    ok2, worst2, nb = True, {}, 0
    for M in (1, 2, 4):
        fam = Z.Family(M)
        wc = WCharge(fam)
        for nm, Y in Z.start_bodies(fam, e, Z.L_HULL, rng, 6):
            if fam.admissibility(Y, e) < -1e-10:
                continue
            nb += 1
            d = wc.parts(Y, e)
            chk = {
                "H_le_W": float(np.max(d["H"] - d["W"])),
                "SC_le_W": float(np.max(d["SC"] - d["W"])),
                "W_le_F": float(np.max(d["W"] - d["F"])),
                "g_le_v": float(np.max(d["G"] - d["V"])),
                "waterfill_identity": float(np.max(np.abs(np.sum(d["U"] * d["M"], axis=0) - d["w"]))),
                "F_is_J": abs(float(np.sum(dt * d["F"])) - fam.J(Y, e)),
            }
            for k, v in chk.items():
                worst2[k] = max(worst2.get(k, -np.inf), v)
            ok2 &= bool(chk["H_le_W"] <= 1e-11 and chk["SC_le_W"] <= 1e-11 and chk["W_le_F"] <= 1e-11
                        and chk["g_le_v"] <= 1e-11 and chk["waterfill_identity"] <= 1e-10 and chk["F_is_J"] <= 1e-10)
    gates["G2_inequalities"] = {"pass": bool(ok2 and nb >= 10), "bodies": nb, "worst": worst2}

    # G3: gradient of int W against central differences on admissible random bodies
    worst3 = 0.0
    for M in (1, 2, 4):
        fam = Z.Family(M)
        wc = WCharge(fam)
        Y = [Y for nm, Y in Z.start_bodies(fam, e, 0.5, rng, 2) if nm.startswith("random")][0]
        _, g = wc.IW_grad(Y, e)
        g = g.ravel()
        y = Y.ravel()
        for i in rng.choice(len(y), size=min(40, len(y)), replace=False):
            dd = np.zeros(len(y))
            dd[i] = 1e-6
            fd = (wc.IW((y + dd).reshape(Y.shape), e) - wc.IW((y - dd).reshape(Y.shape), e)) / 2e-6
            worst3 = max(worst3, abs(fd - g[i]))
    gates["G3_gradient"] = {"pass": bool(worst3 < 1e-6), "worst_abs_error": worst3}
    save()

    # Measurements: minimise int W over each family, nested M = 1, 2, 4, 8
    meas = R["measure"]
    stage_best, best_prev = {}, None
    plan = ((1, 3, 400), (2, 4, 400), (4, 2, 300), (8, 0, 200))
    for M, n_random, maxiter in plan:
        if time.time() - t_start > budget_minutes * 60.0 * 0.75:
            meas["M%d" % M] = {"skipped": "time budget"}
            print("STAGE M=%d skipped (time budget)" % M, flush=True)
            continue
        fam = Z.Family(M)
        starts = []
        if best_prev is not None and fam.M == 2 * best_prev[0].M:
            starts.append(("embedded", fam.embed_from(best_prev[0], best_prev[1])))
        if M <= 4:
            for l0 in ((0.3, 0.45, Z.L_HULL, 0.7) if M == 1 else (Z.L_HULL,)):
                starts += [("%s_l%.2f" % (nm, l0), Y0) for nm, Y0 in Z.start_bodies(fam, e, l0, rng, n_random)]
        b, r = optimise_W(fam, e, starts, maxiter=maxiter, label="M%d" % M)
        meas["M%d" % M] = {"best": body_out(fam, e, b), "runs": r}
        if b is not None:
            stage_best[M] = (fam, b)
            best_prev = (fam, b["Y"])
            print("STAGE M=%d N=%d best IW=%.9f J=%.9f H=%.6f SC=%.6f l=%.6f accel(0,90)=%s,%s slack=%.2e start=%s/%s"
                  % (M, N, b["IW"], b["J"], b["H"], b["SC"], b["l"], b["accel_0"], b["accel_90"], b["slack"],
                     b["start"], b["how"]), flush=True)
        save()

    # G4: the reported minimum is a property of the body, not of the discretisation
    g4 = {}
    ok4 = bool(stage_best)
    if stage_best:
        Mb = min(stage_best, key=lambda M: stage_best[M][1]["IW"])
        fam, b = stage_best[Mb]
        Y = b["Y"]
        base = b["IW"]
        fine = WCharge(Z.Family(Mb, panels_per_pi=32, gl=20)).IW(Y, e)
        r2 = WCharge(fam).IW(Z.refine(Y), Z.mesh(2 * N))
        r4 = WCharge(fam).IW(Z.refine(Z.refine(Y)), Z.mesh(4 * N))
        J2 = fam.J(Z.refine(Y), Z.mesh(2 * N))
        g4 = {"M": Mb, "IW": base, "IW_fine_theta": fine, "IW_2N": r2, "IW_4N": r4, "J": b["J"], "J_2N": J2}
        ok4 = bool(abs(fine - base) < 5e-3 and abs(r2 - base) < 5e-3 and abs(r4 - r2) < 5e-3
                   and abs(J2 - b["J"]) < 1e-10)
        print("CHECK G4 M=%d IW=%.9f fine_theta=%.9f N2=%.9f N4=%.9f J=%.9f J_2N=%.9f"
              % (Mb, base, fine, r2, r4, b["J"], J2), flush=True)
    gates["G4_discretisation"] = dict(g4, **{"pass": ok4})

    # G5: reported bodies are admissible and W <= J on them
    rep = [stage_best[M][1] for M in sorted(stage_best)]
    ok5 = bool(rep and all(b["slack"] >= -1e-8 and b["IW"] <= b["J"] + 1e-12 for b in rep))
    gates["G5_reported"] = {"pass": ok5, "count": len(rep)}
    gates["all_pass"] = bool(all(v["pass"] for k, v in gates.items() if isinstance(v, dict)))

    P = R["pred"]
    best_all = min((stage_best[M][1] for M in stage_best), key=lambda b: b["IW"], default=None)
    m = None if best_all is None else best_all["IW"]
    P["D1_gates"] = gates["all_pass"]
    P["D2_min_IW_ge_2.0"] = None if m is None else bool(m >= 2.0)
    P["D3_min_IW_ge_1.8"] = None if m is None else bool(m >= 1.8)
    P["D4_IW_below_hull_1e-3"] = None if m is None else bool(m <= Z.J_HULL_MIN - 1e-3)
    P["D5_minimiser_J_ge_2.16"] = None if best_all is None else bool(best_all["J"] >= 2.16)
    if m is None:
        outcome = "no body"
    elif m <= 1.70:
        outcome = "W-floors capped low"
    elif m >= 2.05:
        outcome = "W has room"
    else:
        outcome = "in between"
    R["summary"] = {"min_IW": m, "its_J": None if best_all is None else best_all["J"],
                    "its_H": None if best_all is None else best_all["H"],
                    "its_SC": None if best_all is None else best_all["SC"],
                    "IW_by_M": {str(M): stage_best[M][1]["IW"] for M in sorted(stage_best)},
                    "outcome": outcome}
    save()

    for name, gd in gates.items():
        if isinstance(gd, dict):
            print("GATE %s %s" % (name, "PASS" if gd["pass"] else "FAIL"))
    print("GATE all_pass %s" % gates["all_pass"])
    print("CHECK G2 bodies=%d worst=%s" % (nb, json.dumps(worst2)))
    print("CHECK G3 worst_abs_error=%.3e" % worst3)
    for M in sorted(stage_best):
        b = stage_best[M][1]
        print("MEASURE M=%d IW=%.9f J=%.9f H=%.6f SC=%.6f gap_J_minus_IW=%.6f"
              % (M, b["IW"], b["J"], b["H"], b["SC"], b["J"] - b["IW"]))
    for key, v in P.items():
        print("PRED %s %s" % (key, "not graded" if v is None else ("HELD" if v else "FAILED")))
    print("OUTCOME %s" % outcome)
    print("SUMMARY %s seconds=%.0f" % (json.dumps(R["summary"]), time.time() - t_start))
    return R


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results-arm21a")
    ap.add_argument("--budget-minutes", type=float, default=100.0)
    ap.add_argument("--steps", type=int, default=40)
    args = ap.parse_args(argv)
    R = run(args.out, budget_minutes=args.budget_minutes, N=args.steps)
    return 0 if R["gates"]["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
