"""Two-locus LD metrics from direct haplotype-frequency counting (no EM).

Single source of truth for the LD measures used across the §3 empirical
analysis. Every script in this repository (empirical_pairs.py, stats_empirical.py,
section34_auroc.py) computes r2 / D' / |C| / Delta / D / M through this one
vectorized call so all sections agree exactly.

Convention (allele "1" is the tracked allele at each locus):
    locus A = SNP i, locus B = SNP j
    p_A = P(A=1), p_B = P(B=1)
    D       = x_AB - p_A p_B                       (Lewontin's D)
    D'      = D / D_max         (sign-aware D_max); Dp returned as |D'|
    r^2     = D^2 / (p_A q_A p_B q_B)
    Delta   = P(A|B) - P(B|A) = x_AB/p_B - x_AB/p_A = C + M
    M       = p_A - p_B
    C       = Delta - M = D * (1/p_B - 1/p_A)      (structural component)

Note |C| = |D * (1/p_B - 1/p_A)| reproduces the manuscript caption exactly.

`quants` accepts either Python scalars or numpy arrays for the four haplotype
fractions [x_AB, x_Ab, x_aB, x_ab] (which must sum to 1 per pair) and returns a
dict of arrays/scalars with keys: pA, pB, D, M, Dp, r2, C, Delta.
"""

from __future__ import annotations

import numpy as np


def quants(fracs):
    """Compute LD metrics from haplotype fractions.

    Parameters
    ----------
    fracs : sequence of 4 (scalars or equal-length arrays)
        [x_AB, x_Ab, x_aB, x_ab] — fractions of the four haplotypes, summing to 1.

    Returns
    -------
    dict with keys pA, pB, D, M, Dp (=|D'|), r2, C, Delta.
    """
    x_AB, x_Ab, x_aB, x_ab = (np.asarray(f, dtype=np.float64) for f in fracs)

    pA = x_AB + x_Ab          # P(A = 1)
    pB = x_AB + x_aB          # P(B = 1)
    qA = 1.0 - pA
    qB = 1.0 - pB

    D = x_AB - pA * pB

    with np.errstate(divide="ignore", invalid="ignore"):
        # sign-aware D_max for Lewontin's D'
        D_max = np.where(D >= 0,
                         np.minimum(pA * qB, qA * pB),
                         np.minimum(pA * pB, qA * qB))
        Dprime = np.where(D_max > 0, D / D_max, np.nan)
        Dp = np.abs(Dprime)

        denom = pA * qA * pB * qB
        r2 = np.where(denom > 0, (D * D) / denom, np.nan)

        # structural / conditional decomposition
        inv = np.where((pA > 0) & (pB > 0), (1.0 / pB) - (1.0 / pA), np.nan)
        C = D * inv
        M = pA - pB
        Delta = C + M

    return {"pA": pA, "pB": pB, "D": D, "M": M,
            "Dp": Dp, "r2": r2, "C": C, "Delta": Delta}


# ---------------------------------------------------------------------------
# Fisher-simplex geometry + changepoint helpers (used by the §4 animation
# scripts sim_mc.py / real_mc.py). Additive: the §3 quants() above is unchanged.
# ---------------------------------------------------------------------------

# tetrahedron vertices for the 4 haplotypes (AB, Ab, aB, ab) in 3-D
V = np.array([[0, 0, 1.0], [0, 0.95, -0.34],
              [-0.82, -0.47, -0.34], [0.82, -0.47, -0.34]], float)
LAB = ["AB", "Ab", "aB", "ab"]


def to3d(p):
    """Project haplotype-fraction rows (..., 4) onto the simplex tetrahedron."""
    return np.asarray(p) @ V


def g2_step(y):
    """Step-vs-line goodness: how much better a single changepoint fits y than a
       linear trend. Returns (g2 in [0,1], changepoint index)."""
    y = np.asarray(y, float)
    n = len(y)
    if n < 4:
        return 0.0, n // 2
    t = np.arange(n)
    A = np.polyfit(t, y, 1)
    rss_lin = np.sum((y - np.polyval(A, t)) ** 2) + 1e-12
    best = (1e18, n // 2)
    for k in range(1, n):
        m1 = y[:k].mean(); m2 = y[k:].mean()
        rss = ((y[:k] - m1) ** 2).sum() + ((y[k:] - m2) ** 2).sum()
        if rss < best[0]:
            best = (rss, k)
    return max(0.0, 1 - best[0] / rss_lin), best[1]
