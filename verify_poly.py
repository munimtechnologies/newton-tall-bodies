# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Independent, rotation-averaged polyhedral check of Newton resistance values.

This module deliberately shares no code with newton_hull.py (no envelope, no rim
triangles, no cones, no quadrature). It evaluates the resistance of the polytope
conv(points U regular ns-gon at z = 0) facet by facet with Qhull,

    sum over upper facets F of  area(proj F) / (delta + |grad F|^2),

which converges to the exact value of conv(points U unit disk) as ns grows.

Why rotation averaging (added 2026-11-27, before any study output existed):
the polytope switches between cone apices at a polygon vertex, not at the exact
switch angle b*. That shifts each rim triangle's plane by O(psi^2), with psi the
offset of b* from the nearest vertex, so each switch carries an error c * h^2 * E(frac)
(h = 2 pi / ns) whose coefficient depends on where b* happens to fall between
vertices. Plain Richardson extrapolation in ns does not cancel that term. Averaging
over m rotations of the polygon by r h / m (r = 0..m-1) replaces E(frac) by its mean
up to O(m^-2), leaving a clean c' h^2 term that Richardson then removes.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import ConvexHull

TWO_PI = 2.0 * math.pi


def polyhedral_value(P, delta: float, ns: int, rot: float = 0.0) -> float:
    """Resistance of conv(P U regular ns-gon rotated by rot * 2 pi / ns) over the polygon."""
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    th = (np.arange(ns) + rot) * (TWO_PI / ns)
    S = np.c_[np.cos(th), np.sin(th), np.zeros(ns)]
    X = np.vstack([P, S, [[0.0, 0.0, -1.0]]])
    hull = ConvexHull(X)
    eq = hull.equations
    up = eq[:, 2] > 1e-13
    A = X[hull.simplices[up]]
    d1 = A[:, 1] - A[:, 0]
    d2 = A[:, 2] - A[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    nx, ny, nz = eq[up, 0], eq[up, 1], eq[up, 2]
    g2 = (nx * nx + ny * ny) / (nz * nz)
    ok = area > 0
    with np.errstate(divide="ignore"):
        return float(np.sum(area[ok] / (delta + g2[ok])))


def _richardson(v):
    return [(4.0 * v[i + 1] - v[i]) / 3.0 for i in range(len(v) - 1)]


def check(P, delta: float, levels=(1 << 13, 1 << 14, 1 << 15), m: int = 16) -> dict:
    """Plain and rotation-averaged polyhedral values with Richardson extrapolation.

    The headline number is ``value`` = rotation-averaged Richardson at the two finest
    levels. ``plain_richardson`` is the unaveraged check used by newton-tall-v1.
    """
    plain = [polyhedral_value(P, delta, n) for n in levels]
    rot_mean, rot_spread = [], []
    for n in levels:
        vals = [polyhedral_value(P, delta, n, rot=r / m) for r in range(m)]
        rot_mean.append(float(np.mean(vals)))
        rot_spread.append(float(np.std(vals)))
    rr = _richardson(rot_mean)
    return {"ns": list(levels), "m": m, "plain": plain, "plain_richardson": _richardson(plain),
            "rot_mean": rot_mean, "rot_spread": rot_spread, "rot_richardson": rr, "value": rr[-1]}
