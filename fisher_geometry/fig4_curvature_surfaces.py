"""Figure 4 - Gaussian curvature K(M, D; s) on the fixed-s leaf.

Formal reproduction of manuscript Figure 4: 1x3 heatmaps of the intrinsic
Gaussian curvature K over the feasible (M, D) leaf for s = 0.3, 0.4, 0.5.
K is assembled from the shared symbolic core `md_leaf.py` (the Brioschi route,
which equals the square-root-embedding / Gauss-equation route). The s = 0.5 leaf
has K = 1/4 everywhere; for s < 1/2, K rises toward the boundary-proximal,
low-frequency corners.

Boundary exclusion: points within EPS of a vanishing haplotype are dropped
(EPS = 0.008, matching the manuscript), so the reported K range is taken on the
EPS-inset leaf; the thick black curve is the true feasible boundary (x_h = 0).

Input : none (analytic; curvature via md_leaf metric)
Output: outputs/fisher_geometry/fig4_curvature_surfaces.png  (raster, --dpi)
        outputs/fisher_geometry/fig4_curvature_surfaces.pdf   (vector)
Usage : python fisher_geometry/fig4_curvature_surfaces.py [--strict] [--dpi N]
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

import md_leaf as L

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "outputs", "fisher_geometry")
S_VALUES = [0.3, 0.4, 0.5]
NGRID = 320                  # per-axis heatmap resolution
BOUNDARY_EPS = 0.008         # boundary exclusion (min haplotype freq); matches ms
CONST_TOL = 1e-6             # |K - 1/4| tolerance on the s = 1/2 leaf
AXIS_TOL = 1e-6              # |K(s,0,0) - closed form| tolerance
FIG_DPI = 600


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


def main():
    ap = argparse.ArgumentParser(description="Figure 4 (curvature heatmaps) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    Kgrid = build_K_grid()
    Kfun_pt = L.brioschi_numeric()          # scalar route, for the closed-form checks
    Kclosed = L.closed_form_axis_curvature()

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    panel_stats = {}
    for ax, sv in zip(axes, S_VALUES):
        m_lim = 2 * min(sv, 1 - sv)
        Ms = np.linspace(-m_lim, m_lim, NGRID)
        Ds = np.linspace(-sv**2, sv * (1 - sv), NGRID)
        MM, DD = np.meshgrid(Ms, Ds)
        fr = L.numeric_freqs(sv, MM, DD)
        inset = np.ones_like(MM, dtype=bool)
        for xh in fr:
            inset &= (xh >= BOUNDARY_EPS)
        K = np.where(inset, Kgrid(sv, MM, DD), np.nan)
        kmin, kmax = np.nanmin(K), np.nanmax(K)
        panel_stats[sv] = (kmin, kmax)

        # colour range: guard against a ~0-width span on the constant s=1/2 leaf
        vlo, vhi = kmin, kmax
        if vhi - vlo < 1e-3:
            vlo, vhi = 0.25 - 0.01, 0.25 + 0.01
        cmap = plt.get_cmap("YlOrRd").copy(); cmap.set_bad("white")
        im = ax.pcolormesh(MM, DD, K, cmap=cmap, vmin=vlo, vmax=vhi,
                           shading="auto", rasterized=True)
        # true feasible boundary (x_h = 0)
        Mb = np.linspace(-m_lim, m_lim, 800)
        ax.plot(Mb, Mb**2 / 4 - sv**2, color="black", lw=1.6)
        ax.plot(Mb, sv * (1 - sv) + Mb**2 / 4 - np.abs(Mb) / 2, color="black", lw=1.6)
        ax.axhline(0, color="0.6", ls=":", lw=0.5); ax.axvline(0, color="0.6", ls=":", lw=0.5)
        is_const = abs(kmax - kmin) < CONST_TOL
        title2 = (r"$K = 0.250$ throughout" if is_const
                  else rf"$K \in [{kmin:.3f},\ {kmax:.3f}]$")
        ax.set_title(rf"$s = {sv}$" "\n" + title2, fontsize=11)
        ax.set_xlabel("$M$"); ax.set_ylabel("$D$")
        ax.set_xlim(Ms[0], Ms[-1]); ax.set_ylim(Ds[0], Ds[-1])
        # constant leaf: no colorbar (a 0.24-0.26 bar would suggest false variation)
        if not is_const:
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="K")

    fig.suptitle(r"Gaussian curvature $K(M, D)$ on the Fisher $(M, D)$ leaf"
                 "\n" r"(square-root embedding and Gauss equation, boundary exclusion $\varepsilon=0.008$)",
                 fontweight="bold", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    png = os.path.join(OUTDIR, "fig4_curvature_surfaces.png")
    pdf = os.path.join(OUTDIR, "fig4_curvature_surfaces.pdf")
    fig.savefig(png, dpi=args.dpi); fig.savefig(pdf)
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    # ---- verification ----
    checks = []
    for sv in S_VALUES:
        k_num = Kfun_pt(sv, 0.0, 0.0)
        k_cf = float(Kclosed.subs(L.s, sv))
        checks.append((f"K({sv},0,0) == closed form", abs(k_num - k_cf) < AXIS_TOL,
                       f"{k_num:.6f} vs {k_cf:.6f}"))
    kmin5, kmax5 = panel_stats[0.5]
    checks.append(("s=0.5 leaf has constant K = 1/4",
                   abs(kmax5 - 0.25) < CONST_TOL and abs(kmin5 - 0.25) < CONST_TOL,
                   f"K in [{kmin5:.6f}, {kmax5:.6f}]"))
    checks.append(("K > 0 on every panel (EPS-inset)",
                   all(kmin > 0 for kmin, _ in panel_stats.values()),
                   ", ".join(f"s={s}:min {panel_stats[s][0]:.3f}" for s in S_VALUES)))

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
