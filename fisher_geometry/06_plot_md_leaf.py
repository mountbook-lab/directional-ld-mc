#!/usr/bin/env python3
"""06 - Plot the (M, D) leaf: haplotype-frequency contours over the feasible region.

Outputs: outputs/fisher_geometry/md_leaf_freqs.png
Run from the repository root:
    python fisher_geometry/06_plot_md_leaf.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import md_leaf as L

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "fisher_geometry")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    sv = 0.5
    n = 300
    Ms = np.linspace(-0.6, 0.6, n)
    Ds = np.linspace(-0.4, 0.4, n)
    MM, DD = np.meshgrid(Ms, Ds)
    fr = L.numeric_freqs(sv, MM, DD)
    feas = np.ones_like(fr[0], dtype=bool)
    for xh in fr:
        feas &= (xh >= 0)

    fig, axes = plt.subplots(1, 4, figsize=(15, 3.6))
    for ax, xh, lab in zip(axes, fr, ["x11", "x10", "x01", "x00"]):
        z = np.where(feas, xh, np.nan)
        im = ax.contourf(MM, DD, z, levels=12, cmap="viridis")
        ax.set_title(f"{lab}  (s={sv})"); ax.set_xlabel("M"); ax.set_ylabel("D")
        fig.colorbar(im, ax=ax, shrink=0.8)
    fig.suptitle("Haplotype frequencies on the (M, D) leaf (feasible region)")
    fig.tight_layout()
    out = os.path.join(OUTDIR, "md_leaf_freqs.png")
    fig.savefig(out, dpi=140)
    print(f"wrote {os.path.relpath(out)}")
    print("[done] 06_plot_md_leaf")


if __name__ == "__main__":
    main()
