"""Figure 5 - fixed-s leaves under the square-root embedding.

Formal reproduction of manuscript Figure 5: the fixed-frequency (M, D) leaf as a
curved surface on the Fisher 3-sphere, phi_h = 2*sqrt(x_h) (octant of the radius-2
S^3), shown for s = 0.2, 0.35, 0.5 and colored by intrinsic Gaussian curvature K
on a common scale. The s = 0.5 leaf is a totally geodesic great 2-sphere with
K = 1/4; the others are strictly more curved than the ambient sphere.

Same square-root embedding + fixed Helmert 3-D projection (orthogonal to the
symmetric axis (1,1,1,1)) as the other Fisher-3-sphere figures. This is a
visualization of the induced geometry, NOT a distance-preserving embedding; only
the intrinsic curvature (Brioschi route, projection-independent) is metric.

Input : none (analytic)
Output: outputs/fisher_geometry/fig5_embedded_leaves.png  (raster, --dpi)
        outputs/fisher_geometry/fig5_embedded_leaves.pdf   (vector)
Usage : python fisher_geometry/fig5_embedded_leaves.py [--strict] [--dpi N]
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
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: F401
import numpy as np
import sympy as sp

import md_leaf as L

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "outputs", "fisher_geometry")
S_VALUES = [0.2, 0.35, 0.5]
NGRID = 240                  # per-axis sampling (denser -> smoother surface edges)
SURF_EPS = 0.010             # boundary exclusion (min haplotype freq)
KMIN_DISP = 0.24             # common colour floor (magma)
ELEV, AZIM = 20, -62         # 3-D viewpoint
AXIS_TOL = 1e-6
CONST_TOL = 1e-3
FIG_DPI = 600

_HELMERT = np.array([[1., -1., 0., 0.], [1., 1., -2., 0.], [1., 1., 1., -3.]])
_HELMERT /= np.linalg.norm(_HELMERT, axis=1, keepdims=True)

# magma with a dark-purple (not pure black) floor, so the flat K=1/4 leaf reads
# as a surface rather than a hole. Only the display colormap is offset; the
# K -> value normalization (the common scale) is unchanged.
_MAGMA_DP = mcolors.LinearSegmentedColormap.from_list(
    "magma_dp", plt.get_cmap("magma")(np.linspace(0.16, 1.0, 256)))


def embed3d(x_rows):
    y = 2.0 * np.sqrt(np.clip(x_rows, 0.0, None))
    return y @ _HELMERT.T


def build_K_grid():
    """Vectorized Brioschi curvature K(sv, M_arr, D_arr) from the md_leaf metric."""
    g = L.fisher_metric()
    E, F, G = g[0, 0], g[0, 1], g[1, 1]
    u, v = L.M, L.D
    exprs = {"E": E, "F": F, "G": G,
             "Eu": sp.diff(E, u), "Ev": sp.diff(E, v),
             "Gu": sp.diff(G, u), "Gv": sp.diff(G, v),
             "Fu": sp.diff(F, u), "Fv": sp.diff(F, v),
             "Evv": sp.diff(E, v, 2), "Guu": sp.diff(G, u, 2), "Fuv": sp.diff(F, u, v)}
    fns = {k: sp.lambdify((L.s, L.M, L.D), e, "numpy") for k, e in exprs.items()}

    def K(sv, Mv, Dv):
        shape = np.broadcast(Mv, Dv).shape
        c = {}
        for k, f in fns.items():
            a = np.asarray(f(sv, Mv, Dv), float)
            c[k] = a if a.shape == shape else np.broadcast_to(a, shape).astype(float)
        z = np.zeros(shape)
        B1 = np.stack([
            np.stack([-0.5 * c["Evv"] + c["Fuv"] - 0.5 * c["Guu"], 0.5 * c["Eu"], c["Fu"] - 0.5 * c["Ev"]], -1),
            np.stack([c["Fv"] - 0.5 * c["Gu"], c["E"], c["F"]], -1),
            np.stack([0.5 * c["Gv"], c["F"], c["G"]], -1)], -2)
        B2 = np.stack([
            np.stack([z, 0.5 * c["Ev"], 0.5 * c["Gu"]], -1),
            np.stack([0.5 * c["Ev"], c["E"], c["F"]], -1),
            np.stack([0.5 * c["Gu"], c["F"], c["G"]], -1)], -2)
        denom = (c["E"] * c["G"] - c["F"]**2) ** 2
        return (np.linalg.det(B1) - np.linalg.det(B2)) / denom

    return K


def leaf_surface(sv, Kgrid):
    """Return (P3, triangles, Kvert) for the EPS-inset s-leaf."""
    m_lim = 2 * min(sv, 1 - sv)
    Ms = np.linspace(-m_lim, m_lim, NGRID)
    Ds = np.linspace(-sv**2 - 0.02, sv * (1 - sv) + 0.02, NGRID)
    MM, DD = [a.ravel() for a in np.meshgrid(Ms, Ds)]
    x11, x10, x01, x00 = L.numeric_freqs(sv, MM, DD)
    xr = np.stack([x11, x10, x01, x00], axis=-1)
    keep = xr.min(axis=1) >= SURF_EPS
    Mp, Dp, xr = MM[keep], DD[keep], xr[keep]
    P3 = embed3d(xr)
    Kv = Kgrid(sv, Mp, Dp)
    tri = Triangulation(Mp, Dp)
    v = tri.triangles
    edge = np.max([np.hypot(Mp[v[:, i]] - Mp[v[:, j]], Dp[v[:, i]] - Dp[v[:, j]])
                   for i, j in ((0, 1), (1, 2), (2, 0))], axis=0)
    v = v[edge < 3.0 * (m_lim / NGRID) * np.sqrt(2) * 2]
    return P3, v, Kv


def main():
    ap = argparse.ArgumentParser(description="Figure 5 (embedded leaves) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    Kgrid = build_K_grid()
    surfaces = {sv: leaf_surface(sv, Kgrid) for sv in S_VALUES}
    kmax_all = max(float(np.nanmax(Kv)) for _, _, Kv in surfaces.values())
    norm = mcolors.Normalize(vmin=KMIN_DISP, vmax=kmax_all)

    fig = plt.figure(figsize=(15.5, 4.6))
    axis_K = {}
    for i, sv in enumerate(S_VALUES, 1):
        P3, v, Kv = surfaces[sv]
        ax = fig.add_subplot(1, 3, i, projection="3d")
        pc = Poly3DCollection(P3[v], facecolors=_MAGMA_DP(norm(Kv[v].mean(axis=1))),
                              edgecolors="none", linewidths=0.0,
                              antialiased=False, rasterized=True)
        ax.add_collection3d(pc)
        # per-panel cube centred on the surface -> every leaf fills its box, so
        # the three panels share centre AND apparent size
        ctr = P3.mean(axis=0)
        hp = 0.5 * max(np.ptp(P3[:, c]) for c in range(3))
        ax.set_xlim(ctr[0] - hp, ctr[0] + hp)
        ax.set_ylim(ctr[1] - hp, ctr[1] + hp)
        ax.set_zlim(ctr[2] - hp, ctr[2] + hp)
        ax.view_init(elev=ELEV, azim=AZIM)
        ax.set_axis_off()
        try:
            ax.set_box_aspect((1, 1, 1), zoom=1.9)  # enlarge ~1.5-2x
        except TypeError:
            ax.set_box_aspect((1, 1, 1))
        k_axis = float(L.brioschi_numeric()(sv, 0.0, 0.0))
        axis_K[sv] = k_axis
        extra = "   ·   K = 0.25 constant" if sv == 0.5 else ""
        ax.set_title(rf"$s = {sv}$    $K \approx {k_axis:.2f}$ on axis{extra}",
                     fontsize=11, y=0.97)

    sm = cm.ScalarMappable(norm=norm, cmap=_MAGMA_DP); sm.set_array([])
    cax = fig.add_axes((0.905, 0.22, 0.014, 0.56))
    fig.colorbar(sm, cax=cax, label="Gaussian curvature K")
    fig.suptitle("Fixed-s leaves under the Fisher square-root embedding", fontsize=14,
                 fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.0, right=0.89, top=0.90, bottom=0.0, wspace=-0.02)
    png = os.path.join(OUTDIR, "fig5_embedded_leaves.png")
    pdf = os.path.join(OUTDIR, "fig5_embedded_leaves.pdf")
    # text / title / colorbar stay vector; the rasterized surface bodies are
    # rendered at --dpi inside the PDF
    fig.savefig(png, dpi=args.dpi); fig.savefig(pdf, dpi=args.dpi)
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    # ---- verification ----
    checks = []
    Kclosed = L.closed_form_axis_curvature()
    for sv in S_VALUES:
        k_cf = float(Kclosed.subs(L.s, sv))
        checks.append((f"K({sv},0,0) == closed form", abs(axis_K[sv] - k_cf) < AXIS_TOL,
                       f"{axis_K[sv]:.6f} vs {k_cf:.6f}"))
    _, _, Kv5 = surfaces[0.5]
    checks.append(("s=0.5 leaf has constant K = 1/4",
                   float(np.nanmax(Kv5) - np.nanmin(Kv5)) < CONST_TOL
                   and abs(float(np.nanmean(Kv5)) - 0.25) < CONST_TOL,
                   f"K in [{np.nanmin(Kv5):.6f}, {np.nanmax(Kv5):.6f}]"))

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
