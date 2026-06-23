#!/usr/bin/env python3
"""08 - (M, C) representation of the (M, D) leaf.

Maps the leaf coordinates to the manuscript's (M, C) plane, where
    M = p_A - p_B,
    C = D * (1/p_B - 1/p_A),
with p_A = x11 + x10, p_B = x11 + x01. Shows how the rectangular (M, D)
feasible region maps into the (M, C) representation used in the empirical figures.

Outputs: outputs/fisher_geometry/mc_representation.png
Run from the repository root:
    python fisher_geometry/08_plot_mc_representation.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import md_leaf as L

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "fisher_geometry")


def mc_from_leaf(sv, Mv, Dv):
    x11, x10, x01, x00 = L.numeric_freqs(sv, Mv, Dv)
    pA = x11 + x10
    pB = x11 + x01
    Mval = pA - pB
    with np.errstate(divide="ignore", invalid="ignore"):
        C = Dv * (1.0 / pB - 1.0 / pA)
    return Mval, C


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    for ax, sv in zip(axes, (0.5, 0.35, 0.2)):
        Ms = np.linspace(-0.5, 0.5, 60)
        Ds = np.linspace(-0.3, 0.3, 60)
        Mout, Cout, col = [], [], []
        for Mv in Ms:
            for Dv in Ds:
                if not L.feasible(sv, Mv, Dv):
                    continue
                m, c = mc_from_leaf(sv, Mv, Dv)
                if np.isfinite(c):
                    Mout.append(m); Cout.append(c); col.append(Dv)
        sc = ax.scatter(Mout, Cout, c=col, s=6, cmap="coolwarm")
        ax.axhline(0, color="0.6", lw=0.6); ax.axvline(0, color="0.6", lw=0.6)
        ax.set_title(f"(M, C) image of leaf, s={sv}")
        ax.set_xlabel("M = pA - pB"); ax.set_ylabel("C = D(1/pB - 1/pA)")
        fig.colorbar(sc, ax=ax, shrink=0.8, label="D")
    fig.tight_layout()
    out = os.path.join(OUTDIR, "mc_representation.png")
    fig.savefig(out, dpi=140)
    print(f"wrote {os.path.relpath(out)}")
    print("[done] 08_plot_mc_representation")


if __name__ == "__main__":
    main()
