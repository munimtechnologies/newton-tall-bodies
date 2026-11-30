#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name; no human has checked it.
"""Arm 13a: per-level and per-cell lower bounds on Newton's infinite-height drag that use the inradius.

Implements Lemma A (dual linearisation) and Lemma B (the extremal law and its monotonicity) of
NOTE-ARM13-DESIGN.md, with the extension (Lemma B'), the sub-interval scheme and the infeasibility test of
NOTE-ARM13A-CELL.md. Pre-registration: PREREG-ARM13A.md.

Notation (NOTE-ARM11-INRADIUS.md): u concave on the unit disk, 0 <= u <= 1, K_t = {u > t}, h its support
function about the centre, S_t its surface-area measure, A = |K_t|, P = per K_t, w = -A', rho = min h,
mu_t = law of h under S_t (mass P, mean int h dmu = 2A, support in [rho, 1]), v = -dh/dt,
J_t = int v^3 dS_t and J_inf = int_0^1 J_t dt.

Pure Python (math only). Rigorous sums are lower Riemann sums of monotone integrands, reduced by a stated
relative float margin (FLOAT_MARGIN); this is a written error bound, not interval arithmetic.
"""
import math

PI = math.pi
RHO_FLOOR = 1e-12      # rho is never taken below this; raising rho can only lower the bound (Lemma B')
FLOAT_MARGIN = 1e-9    # relative margin taken off every rigorous sum
INF = float("inf")


# ----------------------------------------------------------------------------------------------- Lemma A
def psi(kappa, x):
    """psi_kappa(x) = min over v >= x of (v^3 - kappa v), for x >= 0. Convex and nondecreasing in x."""
    if kappa > 0.0:
        lam = math.sqrt(kappa / 3.0)
        if x < lam:
            return -2.0 * lam ** 3
    return x ** 3 - kappa * x


def gamma_fn(t, anchors):
    """Gamma_t(h) = max(0, max over anchors (s, r) with s < t of (r - h) / (t - s)).

    Each anchor (s, r) needs r <= rho(s) (a LOWER bound on the inradius at height s). Gamma_t is convex and
    nonincreasing in h, nondecreasing in every r and, for h in [0, 1], nonincreasing in t."""
    act = [(float(s), float(r)) for (s, r) in anchors if s < t]

    def g(h):
        best = 0.0
        for s, r in act:
            val = (r - h) / (t - s)
            if val > best:
                best = val
        return best
    return g


def elementary_U(a):
    """Q(a) = min(4 + 2a, 2 pi) >= Pmax(a) (Lemma 2 of LOWER-BOUND.md); nondecreasing."""
    return min(4.0 + 2.0 * a, 2.0 * PI)


# ----------------------------------------------------------------------------------------------- Lemma B
def ucap_of(rho, P):
    """Largest u allowed for the law: c_rho(rho cosh u) = 2 rho sinh u may not pass P, and rho cosh u <= 1."""
    if P <= 0.0 or rho >= 1.0:
        return 0.0
    return min(math.asinh(P / (2.0 * rho)), math.acosh(1.0 / rho))


def mean_sum(U, rho, P):
    """int h dmu for mu = the curve c_rho on [rho, rho cosh U] plus the remaining mass at rho cosh U.
    Nondecreasing in U on [0, ucap]: d/dU = rho sinh U (P - 2 rho sinh U) >= 0."""
    s, c = math.sinh(U), math.cosh(U)
    rest = P - 2.0 * rho * s
    if rest < 0.0:
        rest = 0.0
    return rho * rho * (U + s * c) + rho * c * rest


def max_mean(rho, P):
    """M(P, rho) = P - int_rho^1 min(P, c_rho): the largest mean of any law obeying Lemma 3 with support in
    [rho, 1]. Nondecreasing in P and in rho (NOTE-ARM13A-CELL.md, Lemma C)."""
    rho = min(max(rho, RHO_FLOOR), 1.0)
    return mean_sum(ucap_of(rho, P), rho, P)


class Law(object):
    """The extended extremal law mu~(A, P, rho) of Lemma B' (NOTE-ARM13A-CELL.md).

    Distribution function F(eta) = c_rho(eta) = 2 sqrt(eta^2 - rho^2) on [rho, m) and P from m on, with
    eta = rho cosh u and m = rho cosh U. regime 'interior': the mean equation holds (U rounded so that the mean
    is >= 2A, which can only lower every bound, by B3); 'low': rho P >= 2A, all mass at rho; 'high': 2A is
    above the largest reachable mean M(P, rho), U = ucap; 'empty': P = 0."""
    __slots__ = ("A", "rho", "P", "U", "m", "rest", "regime")

    def __init__(self, A, P, rho):
        if rho > 1.0 + 1e-12:
            raise ValueError("rho > 1 is impossible inside the unit disk")
        rho = min(max(float(rho), RHO_FLOOR), 1.0)
        self.A, self.P, self.rho = float(A), max(float(P), 0.0), rho
        twoA = 2.0 * self.A
        if self.P <= 0.0:
            self.U, self.regime = 0.0, "empty"
        else:
            uc = ucap_of(rho, self.P)
            if rho * self.P >= twoA:
                self.U, self.regime = 0.0, "low"
            elif mean_sum(uc, rho, self.P) < twoA:
                self.U, self.regime = uc, "high"
            else:
                lo, hi = 0.0, uc
                for _ in range(200):
                    mid = 0.5 * (lo + hi)
                    if mid <= lo or mid >= hi:
                        break
                    if mean_sum(mid, rho, self.P) >= twoA:
                        hi = mid
                    else:
                        lo = mid
                self.U, self.regime = hi, "interior"
        self.m = rho * math.cosh(self.U)
        self.rest = max(0.0, self.P - 2.0 * rho * math.sinh(self.U))

    def nodes(self, n, rule="lower"):
        """(h, mass) pairs covering the law: n equal cells in u on [0, U] plus the atom at m.

        rule 'lower' puts each cell's mass at its right end (largest h), so for an integrand that is
        nonincreasing in h the sum is a lower bound; 'upper' uses the left end; 'mid' the midpoint in u."""
        out = []
        if self.U > 0.0 and n > 0:
            rho, U = self.rho, self.U
            prev = 0.0
            for i in range(1, n + 1):
                ur = U * i / n
                ul = U * (i - 1) / n
                sr = math.sinh(ur)
                mass = 2.0 * rho * (sr - prev)
                prev = sr
                if rule == "lower":
                    u = ur
                elif rule == "upper":
                    u = ul
                else:
                    u = 0.5 * (ul + ur)
                out.append((rho * math.cosh(u), mass))
        if self.rest > 0.0:
            out.append((self.m, self.rest))
        return out


def integrate(law, f, n, rule="mid"):
    """Plain quadrature of int f dmu (no margin)."""
    return sum(f(h) * m for h, m in law.nodes(n, rule))


def lower_integral(law, f, n):
    """Rigorous lower bound on int f dmu for f NONINCREASING in h (lower Riemann sum minus the float margin)."""
    terms = [f(h) * m for h, m in law.nodes(n, "lower")]
    return sum(terms) - FLOAT_MARGIN * sum(abs(x) for x in terms)


# ----------------------------------------------------------------------------------------------- per level
def level_primal(law, gam, w, n=4000):
    """min int v^3 dmu over v >= Gamma(h) with int v dmu = w (water-filling, v = max(Gamma, lambda)).

    Midpoint quadrature, NOT rigorous; used to check the dual. Returns (cost, lambda); cost is inf when
    int Gamma dmu > w (the coupling fails for every admissible law, by B1)."""
    G = [(gam(h), m) for h, m in law.nodes(n, "mid")]
    I0 = sum(g * m for g, m in G)
    if I0 > w * (1.0 + 1e-9) + 1e-12:
        return INF, None
    if I0 >= w * (1.0 - 1e-10):
        return sum(g ** 3 * m for g, m in G), 0.0
    lo, hi = 0.0, w / law.P
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if sum(max(g, mid) * m for g, m in G) < w:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    return sum(max(g, lam) ** 3 * m for g, m in G), lam


def level_dual(law, gam, w, kappa, n=2000):
    """Rigorous lower bound kappa w + int psi_kappa(Gamma) dmu (Lemma A), split as in NOTE-ARM13-DESIGN.md:
    int (psi_kappa(Gamma) - psi_kappa(0)) dmu + psi_kappa(0) P, the first integrand >= 0 and nonincreasing."""
    p0 = psi(kappa, 0.0)
    s = lower_integral(law, lambda h: psi(kappa, gam(h)) - p0, n)
    return kappa * w + s + p0 * law.P


# ----------------------------------------------------------------------------------------------- per cell
def cell_bound(t_lo, t_hi, A_lo, A_hi, drop_lo, drop_hi, rho_lo, r0, slope, anchors, kappas,
               U_of_A=elementary_U, nP=32, n_sub=4, nq=160, detail=False):
    """Rigorous lower bound on int_{t_lo}^{t_hi} J_t dt for EVERY admissible body whose level data obey:

      A_lo <= A(t) <= A_hi on the cell, and drop_lo <= A(t_lo) - A(t_hi) <= drop_hi;
      rho_lo <= rho(t) <= r0 - slope (t - t_lo) on the cell (slope >= 0; from concavity of rho);
      rho(s) >= r for every anchor (s, r), and every anchor has s <= t_lo;
      P(t) <= U_of_A(A(t)) with U_of_A nondecreasing.

    For each kappa in kappas: kappa x drop + sum over sub-intervals [ta, tb] of (tb - ta) x L, where L is the
    least, over P-intervals [P_i, P_n] covering [2 pi rho_lo, min(U(A_hi), 2 A_hi / rho_lo)], of
    int (psi(Gamma_tb) - psi(0)) dmu~(A_hi, P_i, min(rho_up(ta), 2 A_hi / P_i)) + psi(0) P_n
    (Lemma B'). P-intervals with M(P_n, rho_up(ta)) < 2 A_lo hold no admissible law and are skipped (Lemma C).
    Returns the best value over kappas (or inf if the data admit no body), and an info dict if detail."""
    if not (t_hi > t_lo and drop_hi >= drop_lo >= 0.0 and A_hi >= A_lo >= 0.0):
        raise ValueError("bad cell data")
    for s, _r in anchors:
        if s > t_lo:
            raise ValueError("anchor above the cell")
    slope = max(0.0, slope)
    Pmin = 2.0 * PI * rho_lo
    Pmax = U_of_A(A_hi) * (1.0 + 1e-12)
    if rho_lo > 0.0:
        Pmax = min(Pmax, 2.0 * A_hi / rho_lo * (1.0 + 1e-12))
    info = {"skipped_intervals": 0, "regimes": {}, "best_kappa": None, "per_kappa": []}
    if Pmin > Pmax:
        return (INF, info) if detail else INF
    blocks = []
    for j in range(n_sub):
        ta = t_lo + (t_hi - t_lo) * j / n_sub
        tb = t_lo + (t_hi - t_lo) * (j + 1) / n_sub
        rho_up = max(r0 - slope * (ta - t_lo), rho_lo, RHO_FLOOR)
        gam = gamma_fn(tb, anchors)
        cands = []
        for i in range(nP):
            P_i = Pmin + (Pmax - Pmin) * i / nP
            P_n = Pmin + (Pmax - Pmin) * (i + 1) / nP
            if max_mean(rho_up, P_n) * (1.0 + 1e-9) < 2.0 * A_lo:
                info["skipped_intervals"] += 1
                continue
            rp = rho_up if P_i <= 0.0 else min(rho_up, 2.0 * A_hi / P_i)
            law = Law(A_hi, P_i, rp)
            info["regimes"][law.regime] = info["regimes"].get(law.regime, 0) + 1
            cands.append(([(gam(h), m) for h, m in law.nodes(nq, "lower")], P_n))
        if not cands:
            return (INF, info) if detail else INF
        blocks.append((tb - ta, cands))
    best, best_k = -INF, None
    for kappa in kappas:
        p0 = psi(kappa, 0.0)
        total = kappa * (drop_lo if kappa >= 0.0 else drop_hi)
        mag = abs(total)
        for delta, cands in blocks:
            L = INF
            for gs, P_n in cands:
                s = 0.0
                for g, m in gs:
                    s += (psi(kappa, g) - p0) * m
                val = s * (1.0 - FLOAT_MARGIN) + p0 * P_n
                if val < L:
                    L = val
            total += delta * L
            mag += delta * abs(L)
        total -= FLOAT_MARGIN * mag
        info["per_kappa"].append((kappa, total))
        if total > best:
            best, best_k = total, kappa
    info["best_kappa"] = best_k
    return (best, info) if detail else best
