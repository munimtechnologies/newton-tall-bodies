# Arm 17s: exact splittings of Newton's infinite-height drag J.
# MV2 of Munim, Inc. Apache-2.0. Written 2026-12-08 by AI agents working in MV2's name; desk-checked only
# before its first run. Reasoning and proofs: NOTE-ARM17-SPLIT.md.
#
# Notation (as in the rest of the repository): u concave on the unit disk D, 0 <= u <= 1, S_t = {u >= t},
# h(theta, t) the support function of S_t about the centre of D (so h(theta, 0) = 1), v = -h_t,
# rho = h + h_thth, J = int_0^1 int v^3 rho dtheta dt, x(theta, t) = h e_theta + h_theta e_theta^perp the
# boundary point with outward normal theta, |x|^2 = h^2 + h_theta^2.
#
# Identities checked here (all for smooth bodies; the hull closed forms also cover segment tops):
#   (A) per level: int v^3 rho = int h v^3 + (3/2) int v^2 d/dt(h_theta^2)
#   (B) per level: int v^3 rho = 4 int h v^3 + (3/2) int v^2 d/dt|x|^2
#   (C) whole body: J = 4 intint h v^3 - (3/2) int v(.,1)^2 (1 - |x(.,1)|^2) + 3 intint (1 - |x|^2) v v_t,
#       the last term >= 0 (v nondecreasing in t, |x| <= 1) and = 0 on hull bodies (v constant in t).
#
# Test bodies are Minkowski combinations S_t = a(t) D + sum_i b_i(t) T_i with a = 1 - sum b_i >= 0,
# b_i(0) = 0, b_i' >= 0, b_i'' >= 0 and T_i inside D (ellipses or points), so that
# h = 1 - sum b_i(t) (1 - h_i(theta)) is concave and nonincreasing in t: each is a real convex body.

import argparse
import json
import math
import os
import sys

import numpy as np

TWO_PI = 2.0 * math.pi


def theta_grid(n):
    return np.arange(n) * TWO_PI / n


def d_theta(f, order=1):
    """Spectral derivative of a smooth periodic sample on the uniform grid."""
    n = f.shape[-1]
    k = np.fft.fftfreq(n, d=1.0 / n)
    mult = (1j * k) ** order
    if order % 2 == 1 and n % 2 == 0:
        mult[n // 2] = 0.0
    return np.real(np.fft.ifft(np.fft.fft(f, axis=-1) * mult, axis=-1))


def ellipse_support(theta, c=(0.0, 0.0), p=0.0, q=0.0, phi=0.0):
    """Support function of the ellipse with centre c, semi-axes p, q, axis angle phi (p = q = 0: a point)."""
    c1, c2 = c
    a = theta - phi
    return c1 * np.cos(theta) + c2 * np.sin(theta) + np.sqrt((p * np.cos(a)) ** 2 + (q * np.sin(a)) ** 2)


def ellipse_inside_disk(c, p, q):
    return math.hypot(c[0], c[1]) + max(p, q) <= 1.0 + 1e-12


class Poly:
    """b(t) = sum coeffs[k] t^k."""

    def __init__(self, coeffs):
        self.c = list(coeffs)

    def __call__(self, t):
        return sum(ck * t ** k for k, ck in enumerate(self.c))

    def d1(self, t):
        return sum(k * ck * t ** (k - 1) for k, ck in enumerate(self.c) if k >= 1)

    def d2(self, t):
        return sum(k * (k - 1) * ck * t ** (k - 2) for k, ck in enumerate(self.c) if k >= 2)


class Body:
    """S_t = a(t) D + sum b_i(t) T_i."""

    def __init__(self, name, parts, n_theta=4096):
        self.name = name
        self.parts = [(Poly(b), dict(T)) for b, T in parts]
        self.theta = theta_grid(n_theta)
        self.hT = [ellipse_support(self.theta, **T) for _, T in self.parts]

    def check_valid(self, n_t=401):
        for _, T in self.parts:
            if not ellipse_inside_disk(T.get("c", (0, 0)), T.get("p", 0.0), T.get("q", 0.0)):
                return False, "top part outside D"
        for t in np.linspace(0.0, 1.0, n_t):
            s = 0.0
            for b, _ in self.parts:
                if b(t) < -1e-12 or b.d1(t) < -1e-12 or b.d2(t) < -1e-12:
                    return False, "b_i must be >= 0, nondecreasing and convex"
                s += b(t)
            if s > 1.0 + 1e-12:
                return False, "a(t) < 0"
        for b, _ in self.parts:
            if abs(b(0.0)) > 1e-12:
                return False, "b_i(0) != 0"
        return True, "ok"

    def level(self, t):
        h = np.ones_like(self.theta)
        v = np.zeros_like(self.theta)
        vt = np.zeros_like(self.theta)
        for (b, _), hT in zip(self.parts, self.hT):
            gap = 1.0 - hT
            h = h - b(t) * gap
            v = v + b.d1(t) * gap
            vt = vt + b.d2(t) * gap
        return h, v, vt


def gauss_legendre_01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def analyze(body, n_t=48):
    """Return the direct J and the three splittings, with their parts."""
    dth = TWO_PI / body.theta.size
    ts, ws = gauss_legendre_01(n_t)
    acc = {"direct": 0.0, "A_first": 0.0, "A_second": 0.0, "B_first": 0.0, "B_second": 0.0,
           "C_accel": 0.0, "max_level_err_A": 0.0, "max_level_err_B": 0.0, "min_accel_integrand": float("inf")}
    for t, w in zip(ts, ws):
        h, v, vt = body.level(t)
        hth = d_theta(h, 1)
        hthth = d_theta(h, 2)
        vth = d_theta(v, 1)
        rho = h + hthth
        direct = np.sum(v ** 3 * rho) * dth
        hv3 = np.sum(h * v ** 3) * dth
        dt_hth2 = 2.0 * hth * (-vth)
        a_second = 1.5 * np.sum(v ** 2 * dt_hth2) * dth
        dt_x2 = -2.0 * (h * v + hth * vth)
        b_second = 1.5 * np.sum(v ** 2 * dt_x2) * dth
        one_minus_x2 = 1.0 - h ** 2 - hth ** 2
        accel_int = 3.0 * one_minus_x2 * v * vt
        acc["min_accel_integrand"] = min(acc["min_accel_integrand"], float(np.min(accel_int)))
        acc["direct"] += w * direct
        acc["A_first"] += w * hv3
        acc["A_second"] += w * a_second
        acc["B_first"] += w * 4.0 * hv3
        acc["B_second"] += w * b_second
        acc["C_accel"] += w * np.sum(accel_int) * dth
        scale = max(1.0, abs(direct))
        acc["max_level_err_A"] = max(acc["max_level_err_A"], abs(direct - hv3 - a_second) / scale)
        acc["max_level_err_B"] = max(acc["max_level_err_B"], abs(direct - 4.0 * hv3 - b_second) / scale)
    h1, v1, _ = body.level(1.0)
    hth1 = d_theta(h1, 1)
    acc["C_top"] = -1.5 * float(np.sum(v1 ** 2 * (1.0 - h1 ** 2 - hth1 ** 2)) * dth)
    acc["A_total"] = acc["A_first"] + acc["A_second"]
    acc["B_total"] = acc["B_first"] + acc["B_second"]
    acc["C_total"] = acc["B_first"] + acc["C_top"] + acc["C_accel"]
    acc["first_share_A"] = acc["A_first"] / acc["direct"]
    return {k: float(val) for k, val in acc.items()}


# ---------- closed forms (hull bodies over centred segments and points; no FFT, kinks handled exactly) ----------

def hull_segment_closed(l):
    """J of the hull of D x {0} and the centred segment [-l, l] x {0} x {1} (NOTE-ARM10-CEILING s3)."""
    return math.pi - 4.0 * l + 1.5 * math.pi * l ** 2 - (4.0 / 3.0) * l ** 3


def hull_segment_via_C(l, n=64):
    """The same J from splitting (C) with v = 1 - l|cos|, |x(.,1)| = l (acceleration term 0 on hulls):
    J = int [4 v^3 - 2 v^4 - (3/2) v^2 (1 - l^2)] dtheta, using the symmetry 4 x int_0^{pi/2}."""
    x, w = np.polynomial.legendre.leggauss(n)
    th = 0.25 * math.pi * (x + 1.0)
    wt = 0.25 * math.pi * w
    v = 1.0 - l * np.cos(th)
    f = 4.0 * v ** 3 - 2.0 * v ** 4 - 1.5 * v ** 2 * (1.0 - l ** 2)
    return float(4.0 * np.sum(wt * f))


def ridge_numbers(n=200):
    """Full-diameter ridge B_1: J, the first term of (A) and its Jensen bound (27/64) int (1 - |cos|^{4/3})^3."""
    x, w = np.polynomial.legendre.leggauss(n)
    th = 0.25 * math.pi * (x + 1.0)
    wt = 0.25 * math.pi * w
    c = np.cos(th)
    v = 1.0 - c
    first = 4.0 * float(np.sum(wt * (v ** 3 - 0.5 * v ** 4)))
    jensen = (27.0 / 64.0) * 4.0 * float(np.sum(wt * (1.0 - c ** (4.0 / 3.0)) ** 3))
    return {"J_closed": 2.5 * math.pi - 16.0 / 3.0, "J_via_C": hull_segment_via_C(1.0),
            "A_first": first, "A_first_closed": 5.0 * math.pi / 8.0 - 4.0 / 3.0, "A_first_jensen_bound": jensen}


def offset_cone_closed(a):
    return math.pi * (1.0 + 1.5 * a * a)


# ---------- the bodies of the run ----------

def default_bodies(n_theta=4096):
    return [
        Body("cone", [([0.0, 1.0], {"c": (0.0, 0.0)})], n_theta),
        Body("offset_cone_a0.3", [([0.0, 1.0], {"c": (0.3, 0.0)})], n_theta),
        Body("hull_ellipse", [([0.0, 1.0], {"c": (0.1, -0.05), "p": 0.5, "q": 0.2, "phi": 0.3})], n_theta),
        Body("warped_ellipse_t2", [([0.0, 0.0, 1.0], {"c": (0.1, -0.05), "p": 0.5, "q": 0.2, "phi": 0.3})], n_theta),
        Body("two_tops_t2_t3", [([0.0, 0.0, 0.5], {"c": (0.2, 0.0), "p": 0.3, "q": 0.1}),
                                ([0.0, 0.0, 0.0, 0.5], {"c": (-0.3, 0.2)})], n_theta),
        Body("disk_plus_thin_ellipse", [([0.0, 0.6], {"c": (0.0, 0.3), "p": 0.4, "q": 0.4}),
                                        ([0.0, 0.0, 0.0, 0.4], {"c": (0.0, -0.2), "p": 0.6, "q": 0.05})], n_theta),
    ]


def run(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    res = {"bodies": {}, "hull_segments": {}, "ridge": ridge_numbers(), "offset_cones": {}}
    for b in default_bodies():
        ok, why = b.check_valid()
        r = analyze(b)
        r["valid"] = ok
        r["valid_reason"] = why
        res["bodies"][b.name] = r
        rel = lambda key: abs(r[key] - r["direct"]) / r["direct"]
        print("BODY %-24s valid=%s J=%.12f A=%.3e B=%.3e C=%.3e first_share=%.4f accel=%.6e top=%.6f"
              % (b.name, ok, r["direct"], rel("A_total"), rel("B_total"), rel("C_total"), r["first_share_A"],
                 r["C_accel"], r["C_top"]))
    for l in [0.0, 0.3, 0.5553, math.pi / 4.0, 0.9, 1.0]:
        jc = hull_segment_closed(l)
        jv = hull_segment_via_C(l)
        res["hull_segments"]["%.6f" % l] = {"closed": jc, "via_C": jv, "abs_err": abs(jc - jv)}
        print("HULL l=%.6f closed=%.12f via_C=%.12f err=%.2e" % (l, jc, jv, abs(jc - jv)))
    for a in [0.0, 0.3, 0.6]:
        b = Body("oc", [([0.0, 1.0], {"c": (a, 0.0)})], 2048)
        r = analyze(b)
        res["offset_cones"]["%.2f" % a] = {"closed": offset_cone_closed(a), "direct": r["direct"],
                                           "C_total": r["C_total"]}
        print("OFFSETCONE a=%.2f closed=%.12f direct=%.12f C=%.12f" % (a, offset_cone_closed(a), r["direct"],
                                                                         r["C_total"]))
    rd = res["ridge"]
    print("RIDGE J=%.12f via_C=%.12f A_first=%.12f (closed %.12f) jensen_bound=%.6f"
          % (rd["J_closed"], rd["J_via_C"], rd["A_first"], rd["A_first_closed"], rd["A_first_jensen_bound"]))
    # summary gates (see PREREG-ARM17S.md)
    g = {}
    bod = res["bodies"]
    g["S1_all_valid"] = all(v["valid"] for v in bod.values())
    g["S2_identities_1e-9"] = all(max(abs(v[k] - v["direct"]) / v["direct"] for k in ("A_total", "B_total", "C_total"))
                                  < 1e-9 for v in bod.values())
    g["S3_accel_nonneg"] = all(v["min_accel_integrand"] >= -1e-12 for v in bod.values())
    g["S4_accel_zero_on_hulls"] = all(abs(bod[n]["C_accel"]) < 1e-10 for n in ("cone", "offset_cone_a0.3", "hull_ellipse"))
    g["S5_accel_positive_on_warped"] = all(bod[n]["C_accel"] > 1e-6 for n in ("warped_ellipse_t2", "two_tops_t2_t3",
                                                                              "disk_plus_thin_ellipse"))
    g["S6_hull_closed_forms_1e-12"] = all(v["abs_err"] < 1e-12 for v in res["hull_segments"].values())
    g["S7_ridge"] = (abs(rd["J_closed"] - rd["J_via_C"]) < 1e-12 and abs(rd["A_first"] - rd["A_first_closed"]) < 1e-12)
    g["S8_offset_cones_1e-9"] = all(abs(v["direct"] - v["closed"]) / v["closed"] < 1e-9 and
                                    abs(v["C_total"] - v["closed"]) / v["closed"] < 1e-9
                                    for v in res["offset_cones"].values())
    res["gates"] = g
    for k, val in g.items():
        print("CHECK %s %s" % (k, "PASS" if val else "FAIL"))
    print("SUMMARY all_pass=%s" % all(g.values()))
    with open(os.path.join(out_dir, "split_identity_results.json"), "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results-arm17s")
    args = ap.parse_args()
    r = run(args.out)
    sys.exit(0 if all(r["gates"].values()) else 1)
