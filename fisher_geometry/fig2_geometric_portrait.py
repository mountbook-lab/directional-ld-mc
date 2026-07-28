"""Figure 2 - geometric portrait of the fixed-s leaf at s = 0.3.

Formal reproduction of manuscript Figure 2. The s = 0.3 leaf is shown through the
square-root (Fisher) embedding phi_h = 2*sqrt(x_h), which sends the leaf onto the
radius-2 sphere in R^4; for display the 4-D point is projected onto the fixed
3-D Helmert subspace orthogonal to the symmetric axis (1,1,1,1) (the SAME
projection used for the empirical Fisher-3-sphere figure). The triangulated
surface is shaded by intrinsic Gaussian curvature K (computed via the Brioschi
route in md_leaf, so it is projection-independent); the white mesh is the (M,D)
coordinate grid, the cyan curve is linkage equilibrium D = 0, and the coloured
rims are the boundaries where one haplotype vanishes (|D'| = 1).

NOTE: this is a *visualization* of the induced Fisher geometry, NOT a Euclidean
embedding with preserved distances. Only the intrinsic curvature is metric.

Input : none (analytic; K via md_leaf.brioschi_numeric)
Output: outputs/fisher_geometry/fig2_geometric_portrait.png  (raster, --dpi)
        outputs/fisher_geometry/fig2_geometric_portrait.pdf   (vector)
Usage : python fisher_geometry/fig2_geometric_portrait.py [--strict] [--dpi N]
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, colors as mcolors
from matplotlib.tri import Triangulation
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection  # noqa: F401
import numpy as np

import md_leaf as L

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "outputs", "fisher_geometry")
S_LEAF = 0.3                 # the leaf shown
NGRID = 130                  # per-axis sampling of the (M,D) parameter box
SURF_EPS = 0.010             # boundary exclusion: keep points with min_h x_h >= SURF_EPS
KMIN, KMAX = 0.30, 0.70      # curvature color range (matches the manuscript)
GRID_M = (-0.4, -0.2, 0.0, 0.2, 0.4)     # white constant-M coordinate curves
GRID_D = (-0.05, 0.05, 0.10, 0.15)       # white constant-D curves (D=0 is cyan)
ELEV, AZIM = 30, -60         # 3-D viewpoint (chosen to show the concave leaf; the
                             # hand-made original's exact camera is not recoverable)
FIG_DPI = 600

# curvature check leaves (central-curve K(s) closed form)
S_CHECK = [0.2, 0.3, 0.4, 0.5]

# Helmert basis: orthonormal complement of (1,1,1,1); haplotype order [11,10,01,00]
_HELMERT = np.array([[1., -1., 0., 0.], [1., 1., -2., 0.], [1., 1., 1., -3.]])
_HELMERT /= np.linalg.norm(_HELMERT, axis=1, keepdims=True)


def embed3d(x_rows):
    """[x11,x10,x01,x00] rows (N,4) -> Fisher sqrt embedding -> Helmert 3-D (N,3)."""
    y = 2.0 * np.sqrt(np.clip(x_rows, 0.0, None))
    return y @ _HELMERT.T


def freqs_rows(sv, Mv, Dv):
    """Stack the four haplotype frequencies into (...,4) using md_leaf."""
    x11, x10, x01, x00 = L.numeric_freqs(sv, Mv, Dv)
    return np.stack([x11, x10, x01, x00], axis=-1)


# analytic boundary curves (from the md_leaf parametrization)
def _x11(sv, M): return M**2 / 4 - sv**2
def _x10(sv, M): return sv * (1 - sv) + M / 2 + M**2 / 4
def _x01(sv, M): return sv * (1 - sv) - M / 2 + M**2 / 4


def rim(sv, Mspan, Dfun, n=400):
    M = np.linspace(*Mspan, n)
    D = Dfun(sv, M)
    return embed3d(freqs_rows(sv, M, D))


def main():
    ap = argparse.ArgumentParser(description="Figure 2 (geometric portrait) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    sv = S_LEAF
    m_lim = 2 * min(sv, 1 - sv)
    Ms = np.linspace(-m_lim, m_lim, NGRID)
    Ds = np.linspace(_x11(sv, 0.0) - 0.02, sv * (1 - sv) + 0.02, NGRID)
    MM, DD = [a.ravel() for a in np.meshgrid(Ms, Ds)]

    # keep interior points bounded away from the rims (metric divergence)
    fr = freqs_rows(sv, MM, DD)
    keep = fr.min(axis=1) >= SURF_EPS
    Mp, Dp, xr = MM[keep], DD[keep], fr[keep]
    P3 = embed3d(xr)

    # intrinsic Gaussian curvature at each retained vertex (projection-independent)
    Kfun = L.brioschi_numeric()
    Kv = np.array([Kfun(sv, m, d) for m, d in zip(Mp, Dp)])

    # triangulate in (M,D) parameter space; drop long/boundary-spanning triangles
    tri = Triangulation(Mp, Dp)
    v = tri.triangles
    # mask triangles whose vertices straddle a large gap (keeps the surface clean)
    edge = np.max([
        np.hypot(Mp[v[:, i]] - Mp[v[:, j]], Dp[v[:, i]] - Dp[v[:, j]])
        for i, j in ((0, 1), (1, 2), (2, 0))], axis=0)
    good = edge < 3.0 * (m_lim / NGRID) * np.sqrt(2) * 2
    v = v[good]

    norm = mcolors.Normalize(vmin=KMIN, vmax=KMAX)
    face_K = Kv[v].mean(axis=1)
    facecolors = cm.magma(norm(face_K))

    fig = plt.figure(figsize=(11, 9))
    ax = fig.add_subplot(111, projection="3d")
    surf = Poly3DCollection(P3[v], facecolors=facecolors,
                            edgecolors="none", antialiased=False, rasterized=True)
    ax.add_collection3d(surf)

    # explicit white (M,D) coordinate-grid curves on the surface (a few clear
    # lines of constant M and constant D), so the grid reads at reduced size
    grid_eps = SURF_EPS + 0.002
    for k, Mc in enumerate(GRID_M):
        Mv = np.full(300, Mc)
        Dv = np.linspace(_x11(sv, Mc), sv * (1 - sv), 300)
        g = freqs_rows(sv, Mv, Dv)
        ok = g.min(axis=1) >= grid_eps
        if ok.sum() >= 2:
            P = embed3d(g[ok])
            ax.plot(P[:, 0], P[:, 1], P[:, 2], color="white", lw=1.4, zorder=6,
                    label="(M,D) coordinate grid" if k == 0 else None)
    for Dc in GRID_D:                      # D = 0 is drawn separately in cyan
        Mv = np.linspace(-m_lim, m_lim, 400)
        Dv = np.full(400, Dc)
        g = freqs_rows(sv, Mv, Dv)
        ok = g.min(axis=1) >= grid_eps
        if ok.sum() >= 2:
            P = embed3d(g[ok])
            ax.plot(P[:, 0], P[:, 1], P[:, 2], color="white", lw=1.4, zorder=6)

    # cyan linkage-equilibrium curve D = 0
    d0 = rim(sv, (-m_lim, m_lim), lambda s, M: np.zeros_like(M))
    ax.plot(d0[:, 0], d0[:, 1], d0[:, 2], color="cyan", lw=3.0,
            label="$D = 0$  (linkage equilibrium)")
    # coloured rims (a haplotype vanishes -> |D'| = 1)
    r11 = rim(sv, (-m_lim, m_lim), _x11)
    r01 = rim(sv, (0.0, m_lim), _x01)         # upper-right binding boundary
    r10 = rim(sv, (-m_lim, 0.0), _x10)        # upper-left binding boundary
    ax.plot(r11[:, 0], r11[:, 1], r11[:, 2], color="red", lw=4, label=r"$x_{11}=0 \to |D'|=1$")
    ax.plot(r01[:, 0], r01[:, 1], r01[:, 2], color="orange", lw=4, label=r"$x_{01}=0 \to |D'|=1$")
    ax.plot(r10[:, 0], r10[:, 1], r10[:, 2], color="green", lw=4, label=r"$x_{10}=0 \to |D'|=1$")

    # limits + viewpoint + cosmetics
    allP = np.vstack([P3, d0, r11, r01, r10])
    for setlim, col in ((ax.set_xlim, 0), (ax.set_ylim, 1), (ax.set_zlim, 2)):
        setlim(allP[:, col].min(), allP[:, col].max())
    ax.view_init(elev=ELEV, azim=AZIM)
    ax.set_axis_off()
    try:
        ax.set_box_aspect((np.ptp(allP[:, 0]), np.ptp(allP[:, 1]), np.ptp(allP[:, 2])))
    except Exception:
        pass

    sm = cm.ScalarMappable(norm=norm, cmap="magma"); sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("Gaussian curvature K")
    ax.legend(loc="upper left", fontsize=9, framealpha=0.95)
    fig.suptitle(f"Geometric portrait of the s = {sv} leaf\n"
                 "white = (M,D) coordinate grid  ·  coloured rims = a haplotype "
                 "vanishes (|D'|=1)", fontsize=12)
    fig.text(0.5, 0.02, "Visualization of the induced Fisher geometry — NOT a "
             "Euclidean embedding with preserved distances.",
             ha="center", fontsize=8, style="italic", color="0.35")

    png = os.path.join(OUTDIR, "fig2_geometric_portrait.png")
    pdf = os.path.join(OUTDIR, "fig2_geometric_portrait.pdf")
    fig.savefig(png, dpi=args.dpi, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    # ---- verification ----
    checks = []
    # (1) central-curve K(s) matches the closed form on M=D=0
    Kclosed = L.closed_form_axis_curvature()
    import sympy as sp
    for scv in S_CHECK:
        k_num = Kfun(scv, 0.0, 0.0)
        k_cf = float(Kclosed.subs(L.s, scv))
        ok = abs(k_num - k_cf) < 1e-6
        checks.append((f"K({scv},0,0) == closed form", ok, f"{k_num:.6f} vs {k_cf:.6f}"))
    # (2) curvature positive across the retained interior
    ok_pos = bool(np.all(Kv > 0))
    checks.append(("K > 0 across retained surface", ok_pos,
                   f"min K = {Kv.min():.4f}, max K = {Kv.max():.4f}"))

    print("\nEXPECTED vs OBSERVED:")
    all_ok = True
    for name, ok, detail in checks:
        all_ok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:34s} {detail}")
    print(f"\nOVERALL: {'ALL PASS' if all_ok else 'SOME FAILED'}")
    if args.strict and not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
