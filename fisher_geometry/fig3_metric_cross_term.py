"""Figure 3 - normalized metric cross-term rho on fixed-s leaves.

Formal reproduction of manuscript Figure 3. For s in {0.2, 0.3, 0.4, 0.5} the
normalized Fisher cross-term
        rho = g_MD / sqrt(g_MM * g_DD)
is drawn as a heatmap over the feasible (M, D) leaf, with the exact zero set
(black contour). The metric components come from the shared symbolic core
`md_leaf.py`, so the two analytic zero lines M = 0 and D = 0 (where g_MD vanishes
exactly) are reproduced, not fitted.

Boundary exclusion: rho -> +/-1 as a haplotype frequency -> 0, so points within
BOUNDARY_EPS of the rim are dropped; the panel maxima are reported on the
EPS-inset leaf (EPS = 0.010 reproduces the manuscript maxima 0.789/0.818/0.858/
0.959 for s = 0.2/0.3/0.4/0.5).

Color scale: a single COMMON diverging scale (RdBu_r) is shared across all four
panels, symmetric about 0 at +/- max|rho| over every panel. (The hand-made
original used per-panel scales; a common scale is used here so the panels are
directly comparable, per the reproduction spec.)

Input : none (analytic; metric via md_leaf.metric_components)
Output: outputs/fisher_geometry/fig3_metric_cross_term.png  (raster, --dpi)
        outputs/fisher_geometry/fig3_metric_cross_term.pdf   (vector)
Usage : python fisher_geometry/fig3_metric_cross_term.py [--strict] [--dpi N]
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
S_VALUES = [0.2, 0.3, 0.4, 0.5]
NGRID = 500                  # per-axis heatmap resolution
DISPLAY_TOL = 1e-9           # DISPLAY mask: fill color out to the true domain edge
BOUNDARY_EPS = 0.010         # boundary exclusion for STATISTICS only: rho -> +/-1 as
                             # a haplotype vanishes, so the reported max|rho| and the
                             # common color scale are defined on the EPS-inset leaf;
                             # EPS=0.010 reproduces the manuscript panel maxima
                             # (0.789 / 0.818 / 0.858 / 0.959 for s=0.2/0.3/0.4/0.5).
ZERO_TOL = 1e-8              # |rho| must be <= ZERO_TOL on the M=0 and D=0 lines
FIG_DPI = 600
# --- cosmetic-only knobs (do not affect data, domain, scale, or checks) ---
BOX_ASPECT = 0.86            # axes height/width: >0.8 restores the lower-lobe roundness
OUTLINE_LW = 1.9             # feasible-domain outer boundary line width
ZERO_LW = 0.9                # M=0 / D=0 zero-contour line width (kept thin)


# lambdified metric components and rho (built once from the symbolic core)
def _build_rho():
    gMM, gMD, gDD = L.metric_components()
    f_gMM = sp.lambdify((L.s, L.M, L.D), gMM, "numpy")
    f_gMD = sp.lambdify((L.s, L.M, L.D), gMD, "numpy")
    f_gDD = sp.lambdify((L.s, L.M, L.D), gDD, "numpy")

    def rho(sv, Mv, Dv):
        with np.errstate(divide="ignore", invalid="ignore"):
            return f_gMD(sv, Mv, Dv) / np.sqrt(f_gMM(sv, Mv, Dv) * f_gDD(sv, Mv, Dv))
    return rho


def grids():
    """Per-s (MM, DD, rho, feasible-mask)."""
    rho = _build_rho()
    out = {}
    for sv in S_VALUES:
        m_lim = 2 * min(sv, 1 - sv)
        Ms = np.linspace(-m_lim, m_lim, NGRID)
        Ds = np.linspace(-sv**2, sv * (1 - sv), NGRID)
        MM, DD = np.meshgrid(Ms, Ds)
        fr = L.numeric_freqs(sv, MM, DD)
        disp = np.ones_like(MM, dtype=bool)       # DISPLAY: colour to the true edge
        inset = np.ones_like(MM, dtype=bool)      # STATS: EPS-inset (finite max|rho|)
        for xh in fr:
            disp &= (xh >= DISPLAY_TOL)
            inset &= (xh >= BOUNDARY_EPS)
        Rall = rho(sv, MM, DD)
        R = np.where(disp, Rall, np.nan)          # plotted heatmap (fills the domain)
        rmax = float(np.nanmax(np.abs(np.where(inset, Rall, np.nan))))  # reported max
        out[sv] = (Ms, Ds, MM, DD, R, rmax)
    return out, rho


def main():
    ap = argparse.ArgumentParser(description="Figure 3 (metric cross-term) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    data, rho = grids()
    vmax = max(rmax for *_, rmax in data.values())   # COMMON scale (EPS-inset max)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("white")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 11.2))
    im = None
    for ax, sv in zip(axes.ravel(), S_VALUES):
        Ms, Ds, MM, DD, R, rmax = data[sv]
        m_lim = 2 * min(sv, 1 - sv)
        im = ax.pcolormesh(MM, DD, R, cmap=cmap, vmin=-vmax, vmax=vmax,
                           shading="auto", rasterized=True)
        # bold outer boundary of the feasible domain (makes the lower lobe read)
        Mb = np.linspace(-m_lim, m_lim, 800)
        lower = Mb**2 / 4 - sv**2                        # x11 = 0
        upper = sv * (1 - sv) + Mb**2 / 4 - np.abs(Mb) / 2   # min(x10=0, x01=0)
        ax.plot(Mb, lower, color="black", lw=OUTLINE_LW, solid_capstyle="round")
        ax.plot(Mb, upper, color="black", lw=OUTLINE_LW, solid_capstyle="round")
        # zero contour rho = 0 (analytically the M=0 and D=0 lines) kept thin;
        # no extra axis guides, so "thin black = rho=0" is unambiguous
        ax.contour(MM, DD, np.where(np.isnan(R), 0.0, R), levels=[0.0],
                   colors="black", linewidths=ZERO_LW)
        ax.set_title(rf"$s = {sv}$   ·   max$|\rho|$ = {rmax:.4f}", fontsize=9)
        ax.set_xlabel("$M$", fontsize=9); ax.set_ylabel("$D$", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.set_xlim(Ms[0], Ms[-1]); ax.set_ylim(Ds[0], Ds[-1])
        ax.set_box_aspect(BOX_ASPECT)                    # taller box -> rounder lobe

    fig.suptitle(r"Normalized metric cross-term $\rho = g_{MD} / \sqrt{g_{MM} \cdot g_{DD}}$"
                 "\n"
                 r"blue: $\rho<0$;   red: $\rho>0$;   thin black lines: $\rho=0$;   "
                 r"thick black outline: feasible boundary",
                 fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 0.93, 0.95))
    cax = fig.add_axes((0.945, 0.12, 0.015, 0.72))
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"Normalized metric cross-term $\rho$")

    png = os.path.join(OUTDIR, "fig3_metric_cross_term.png")
    pdf = os.path.join(OUTDIR, "fig3_metric_cross_term.pdf")
    fig.savefig(png, dpi=args.dpi)
    fig.savefig(pdf)
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    # ---- verification: rho == 0 on the exact zero lines M=0 and D=0 ----
    checks = []
    for sv in S_VALUES:
        m_lim = 2 * min(sv, 1 - sv)
        # M = 0 line, D spanning the feasible band
        Dline = np.linspace(-sv**2 + 1e-4, sv * (1 - sv) - 1e-4, 400)
        rho_M0 = np.abs(rho(sv, np.zeros_like(Dline), Dline))
        okM = np.nanmax(rho_M0) <= ZERO_TOL
        # D = 0 line, M spanning the feasible width
        Mline = np.linspace(-m_lim + 1e-4, m_lim - 1e-4, 400)
        rho_D0 = np.abs(rho(sv, Mline, np.zeros_like(Mline)))
        okD = np.nanmax(rho_D0) <= ZERO_TOL
        checks.append((f"s={sv}: |rho| ~ 0 on M=0 and D=0", okM and okD,
                       f"max|rho|(M=0)={np.nanmax(rho_M0):.2e}, "
                       f"max|rho|(D=0)={np.nanmax(rho_D0):.2e}"))

    print("\nEXPECTED vs OBSERVED (rho vanishes on the exact zero lines):")
    all_ok = True
    for name, ok, detail in checks:
        all_ok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:34s} {detail}")
    print(f"\nOVERALL: {'ALL PASS' if all_ok else 'SOME FAILED'}")
    if args.strict and not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
