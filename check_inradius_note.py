#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Machine check of the hand numbers in NOTE-ARM11-INRADIUS.md.

Along the ceiling path of NOTE-ARM10-CEILING.md,
    A(t) = pi (1 - t),  P(t) = pi (2 - t),  w(t) = pi,
the centred inradius is forced to rho(t) = 1 - t (Proposition 4 of the note), and the
per-direction bound of Lemma 1' is v >= Gamma_t(h) = (1 - h)/t. Since Gamma_t is linear in h,
int Gamma_t dmu = (P - 2A)/t = w for every admissible h-distribution mu, so v = Gamma_t is forced
and the per-level cost is int ((1 - h)/t)^3 dmu(h). Lemma 3 (flat contact) requires
    mu([rho, eta]) >= min(P, 2 sqrt(eta^2 - rho^2)),
and the cheapest admissible mu (smallest in convex order) follows that curve up to a point m and
puts the rest of the mass at m, with m fixed by int h dmu = 2A.

Pure Python (math only). Usage: python check_inradius_note.py [out.json]
"""
import json
import math
import sys

PI = math.pi
C_SEG = PI / 4.0  # half-length of the centred segment of the ceiling body (NOTE-ARM11-RIGIDITY Prop. 2)


def ceiling_level(t):
    """rho, P, 2A, w on the ceiling path at height t."""
    return 1.0 - t, PI * (2.0 - t), 2.0 * PI * (1.0 - t), PI


def mean_sum(U, rho, P):
    """int h dmu for mu = forced curve on [rho, rho cosh U] plus the remaining mass at rho cosh U."""
    s, c = math.sinh(U), math.cosh(U)
    return rho * rho * (U + s * c) + rho * c * (P - 2.0 * rho * s)


def solve_U(rho, P, twoA):
    """Smallest-spread mu: solve mean_sum(U) = 2A on [0, asinh(P / (2 rho))] (mean_sum is nondecreasing)."""
    umax = math.asinh(P / (2.0 * rho))
    if mean_sum(umax, rho, P) < twoA:
        return None
    if mean_sum(0.0, rho, P) >= twoA:
        return 0.0
    lo, hi = 0.0, umax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mean_sum(mid, rho, P) < twoA:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def simpson(f, a, b, n=2000):
    if n % 2:
        n += 1
    if b <= a:
        return 0.0
    step = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * f(a + i * step)
    return s * step / 3.0


def relaxed_cost(t, n=2000):
    """Per-level lower bound on J_t along the ceiling path with the inradius and flat-contact constraints."""
    rho, P, twoA, w = ceiling_level(t)
    U = solve_U(rho, P, twoA)
    if U is None:
        return float("inf"), None
    m = rho * math.cosh(U)
    rest = max(0.0, P - 2.0 * rho * math.sinh(U))

    def phi(h):
        return ((1.0 - h) / t) ** 3

    def dens(u):  # dG/du for G(h) = 2 sqrt(h^2 - rho^2), h = rho cosh u
        return 2.0 * rho * math.cosh(u)

    forced = simpson(lambda u: phi(rho * math.cosh(u)) * dens(u), 0.0, U, n)
    gamma_int = simpson(lambda u: (1.0 - rho * math.cosh(u)) / t * dens(u), 0.0, U, n) + rest * (1.0 - m) / t
    mass = 2.0 * rho * math.sinh(U) + rest
    hmean = (simpson(lambda u: rho * math.cosh(u) * dens(u), 0.0, U, n) + rest * m) / mass
    info = {"t": t, "U": U, "m": m, "forced_mass": 2.0 * rho * math.sinh(U), "rest_mass": rest,
            "mass": mass, "P": P, "mean_h": hmean, "r": twoA / P, "gamma_int": gamma_int, "w": w}
    return forced + rest * phi(m), info


def holder_cost(t):
    """Plain Hoelder per-level cost w^3 / P^2 on the ceiling path (integrates to pi/2)."""
    return PI / (2.0 - t) ** 2


def hull_I(c=C_SEG):
    """int_0^{2 pi} (1 - c |cos theta|)^3 d theta."""
    return 4.0 * (PI / 2.0 - 3.0 * c + 3.0 * PI * c * c / 4.0 - 2.0 * c ** 3 / 3.0)


def hull_true_cost(t, c=C_SEG):
    """True J_t of the hull of the disk and the centred segment of half-length c (integrates to J(c))."""
    return (1.0 - t) * hull_I(c) + 4.0 * t * c


def integrate_midpoint(f, N):
    return sum(f((k + 0.5) / N) for k in range(N)) / N


def main(argv):
    rows = []
    print("t  relaxed  hoelder  hull_true  m  forced_mass  rest_mass")
    for t in (0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
        val, info = relaxed_cost(t)
        rows.append({"t": t, "relaxed": val, "hoelder": holder_cost(t), "hull_true": hull_true_cost(t),
                     "m": info["m"], "forced_mass": info["forced_mass"], "rest_mass": info["rest_mass"]})
        print("LEVEL t=%.2f relaxed=%.6f hoelder=%.6f hull_true=%.6f m=%.6f forced_mass=%.6f rest_mass=%.6f"
              % (t, val, holder_cost(t), hull_true_cost(t), info["m"], info["forced_mass"], info["rest_mass"]))
    totals = {}
    for N in (200, 400, 800):
        totals[N] = integrate_midpoint(lambda t: relaxed_cost(t, 1000)[0], N)
        print("TOTAL N=%d relaxed_total=%.6f" % (N, totals[N]))
    hold = integrate_midpoint(holder_cost, 800)
    hull = integrate_midpoint(hull_true_cost, 800)
    out = {"levels": rows, "relaxed_total": {str(k): v for k, v in totals.items()},
           "hoelder_total": hold, "hoelder_exact": PI / 2.0,
           "hull_total": hull, "hull_exact": 7.0 * PI ** 3 / 96.0}
    if len(argv) > 1:
        with open(argv[1], "w") as fh:
            json.dump(out, fh, indent=1)
    print("SUMMARY ceiling_relaxed_total=%.6f hoelder_total=%.6f (pi/2=%.6f) hull_total=%.6f (7pi^3/96=%.6f)"
          % (totals[800], hold, PI / 2.0, hull, 7.0 * PI ** 3 / 96.0))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
