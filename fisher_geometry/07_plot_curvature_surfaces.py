#!/usr/bin/env python3
"""07 - Plot curvature: axis K(s) and the constant-curvature s=1/2 leaf.

Panel A: K(s) on the symmetry axis (Brioschi numeric points vs closed form).
Panel B: K over the feasible (M, D) region at s=1/2 (flat at 1/4).

Outputs: outputs/fisher_geometry/curvature_surfaces.png
Run from the repository root:
    python fisher_geometry/07_plot_curvature_surfaces.py
"""
import os
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import md_leaf as L

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "fisher_geometry")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    K = L.brioschi_numeric()
    cf = sp.lambdify((L.s,), L.closed_form_axis_curvature(), "numpy")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.2))

    svals = np.linspace(0.08, 0.92, 80)
    axA.plot(svals, [float(cf(s)) for s in svals], "-", color="#2f6fb3",
             label=r"$1/4+(2s-1)^2/[4s(1-s)]$")
    sp_pts = np.linspace(0.15, 0.85, 12)
    axA.plot(sp_pts, [K(s, 0.0, 0.0) for s in sp_pts], "o", color="#c0392b",
             ms=5, label="Brioschi (numeric)")
    axA.axhline(0.25, color="0.6", ls="--", lw=0.8)
    axA.set_xlabel("s"); axA.set_ylabel("K(s, 0, 0)")
    axA.set_title("Curvature on the symmetry axis"); axA.legend()

    n = 200
    Ms = np.linspace(-0.45, 0.45, n)
    Ds = np.linspace(-0.2, 0.2, n)
    MM, DD = np.meshgrid(Ms, Ds)
    fr = L.numeric_freqs(0.5, MM, DD)
    feas = np.ones_like(fr[0], dtype=bool)
    for xh in fr:
        feas &= (xh >= 1e-9)
    Z = np.full_like(MM, np.nan)
    it = np.argwhere(feas)
    for r, c in it:
        Z[r, c] = K(0.5, MM[r, c], DD[r, c])
    im = axB.contourf(MM, DD, Z, levels=np.linspace(0.20, 0.30, 11), cmap="magma")
    axB.set_xlabel("M"); axB.set_ylabel("D")
    axB.set_title("K on the s=1/2 leaf (constant 1/4)")
    fig.colorbar(im, ax=axB, shrink=0.85)

    fig.tight_layout()
    out = os.path.join(OUTDIR, "curvature_surfaces.png")
    fig.savefig(out, dpi=140)
    print(f"wrote {os.path.relpath(out)}")
    print("[done] 07_plot_curvature_surfaces")


if __name__ == "__main__":
    main()
