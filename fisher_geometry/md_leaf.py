"""Shared symbolic/numeric core for the fixed-frequency (M, D) leaf.

Single source of truth for the Fisher-geometry manuscript. Every numbered
script and appendix check in `fisher_geometry/` imports from here so the
parametrization, the induced Fisher metric, and the curvature routines agree
exactly (no duplicated algebra).

Coordinates
-----------
A two-locus, four-haplotype distribution is parametrized by (s, M, D):

    x11 = s**2       - M**2/4 + D
    x10 = s*(1-s)    + M/2 + M**2/4 - D
    x01 = s*(1-s)    - M/2 + M**2/4 - D
    x00 = (1-s)**2   - M**2/4 + D

with sum_h x_h == 1 identically.  The "(M, D) leaf" fixes s and uses (M, D)
as surface coordinates.

Induced Fisher metric (multinomial information metric)
-----------------------------------------------------
    g_ij = sum_h (d_i x_h)(d_j x_h) / x_h ,   i, j in {M, D}.

Curvature is provided by two independent routes: the Brioschi formula
(`brioschi_curvature`) and the square-root embedding (`embedding_curvature`,
in 04_embedding_curvature.py).
"""

from __future__ import annotations

import sympy as sp

# Symbols (real); s is the fixed marginal, (M, D) are the leaf coordinates.
s, M, D = sp.symbols("s M D", real=True)


def haplotype_freqs():
    """Return the four haplotype frequencies as a dict of sympy expressions."""
    x11 = s**2 - M**2 / 4 + D
    x10 = s * (1 - s) + M / 2 + M**2 / 4 - D
    x01 = s * (1 - s) - M / 2 + M**2 / 4 - D
    x00 = (1 - s) ** 2 - M**2 / 4 + D
    return {"11": x11, "10": x10, "01": x01, "00": x00}


def freqs_list():
    """Haplotype frequencies as an ordered list [x11, x10, x01, x00]."""
    x = haplotype_freqs()
    return [x["11"], x["10"], x["01"], x["00"]]


def fisher_metric():
    """Induced Fisher metric g over coordinates (M, D) as a 2x2 sympy Matrix.

    g[0,0]=g_MM, g[0,1]=g[1,0]=g_MD, g[1,1]=g_DD.
    """
    xs = freqs_list()
    coords = (M, D)
    g = sp.zeros(2, 2)
    for i, ci in enumerate(coords):
        for j, cj in enumerate(coords):
            g[i, j] = sp.simplify(sum(sp.diff(x, ci) * sp.diff(x, cj) / x for x in xs))
    return g


def metric_components():
    """Return (g_MM, g_MD, g_DD) as simplified sympy expressions."""
    g = fisher_metric()
    return g[0, 0], g[0, 1], g[1, 1]


def brioschi_curvature(g=None):
    """Gaussian curvature K(s, M, D) via the Brioschi formula.

    Works for a general first fundamental form E,F,G in coordinates (u,v)=(M,D).
    """
    if g is None:
        g = fisher_metric()
    E, F, G = g[0, 0], g[0, 1], g[1, 1]
    u, v = M, D  # u = first coord (M), v = second coord (D)
    Eu, Ev = sp.diff(E, u), sp.diff(E, v)
    Gu, Gv = sp.diff(G, u), sp.diff(G, v)
    Fu, Fv = sp.diff(F, u), sp.diff(F, v)
    Evv = sp.diff(E, v, 2)
    Guu = sp.diff(G, u, 2)
    Fuv = sp.diff(F, u, v)

    B1 = sp.Matrix([
        [-sp.Rational(1, 2) * Evv + Fuv - sp.Rational(1, 2) * Guu,
         sp.Rational(1, 2) * Eu, Fu - sp.Rational(1, 2) * Ev],
        [Fv - sp.Rational(1, 2) * Gu, E, F],
        [sp.Rational(1, 2) * Gv, F, G],
    ])
    B2 = sp.Matrix([
        [0, sp.Rational(1, 2) * Ev, sp.Rational(1, 2) * Gu],
        [sp.Rational(1, 2) * Ev, E, F],
        [sp.Rational(1, 2) * Gu, F, G],
    ])
    K = (B1.det() - B2.det()) / (E * G - F**2) ** 2
    return K


def brioschi_numeric(g=None):
    """Return a fast numeric K(sv, Mv, Dv) callable via the Brioschi formula.

    The full symbolic K is enormous; instead we lambdify the metric components
    and their partial derivatives individually (small expressions) and assemble
    the Brioschi determinants numerically.  This is the workhorse used by the
    verification scripts.
    """
    if g is None:
        g = fisher_metric()
    E, F, G = g[0, 0], g[0, 1], g[1, 1]
    u, v = M, D
    exprs = {
        "E": E, "F": F, "G": G,
        "Eu": sp.diff(E, u), "Ev": sp.diff(E, v),
        "Gu": sp.diff(G, u), "Gv": sp.diff(G, v),
        "Fu": sp.diff(F, u), "Fv": sp.diff(F, v),
        "Evv": sp.diff(E, v, 2), "Guu": sp.diff(G, u, 2), "Fuv": sp.diff(F, u, v),
    }
    funcs = {k: sp.lambdify((s, M, D), e, "numpy") for k, e in exprs.items()}

    def K(sv, Mv, Dv):
        import numpy as _np
        c = {k: float(f(sv, Mv, Dv)) for k, f in funcs.items()}
        B1 = _np.array([
            [-0.5 * c["Evv"] + c["Fuv"] - 0.5 * c["Guu"], 0.5 * c["Eu"], c["Fu"] - 0.5 * c["Ev"]],
            [c["Fv"] - 0.5 * c["Gu"], c["E"], c["F"]],
            [0.5 * c["Gv"], c["F"], c["G"]],
        ])
        B2 = _np.array([
            [0.0, 0.5 * c["Ev"], 0.5 * c["Gu"]],
            [0.5 * c["Ev"], c["E"], c["F"]],
            [0.5 * c["Gu"], c["F"], c["G"]],
        ])
        denom = (c["E"] * c["G"] - c["F"] ** 2) ** 2
        return (_np.linalg.det(B1) - _np.linalg.det(B2)) / denom

    return K


def closed_form_axis_curvature():
    """K(s) on the symmetry axis M=D=0:  1/4 + (2s-1)**2 / (4 s (1-s))."""
    return sp.Rational(1, 4) + (2 * s - 1) ** 2 / (4 * s * (1 - s))


# ---- numeric helpers (lambdified) ----------------------------------------
def numeric_freqs(sv, Mv, Dv):
    """Numeric [x11,x10,x01,x00] at (s,M,D)."""
    f = sp.lambdify((s, M, D), freqs_list(), "numpy")
    return f(sv, Mv, Dv)


def feasible(sv, Mv, Dv, tol=0.0):
    """True iff all four haplotype frequencies are >= -tol at (s,M,D)."""
    return all(xi >= -tol for xi in numeric_freqs(sv, Mv, Dv))
