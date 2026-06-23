#!/usr/bin/env python3
"""05 - Feasible domain of the (M, D) leaf from haplotype non-negativity.

For a fixed s, the feasible (M, D) region is the set where all four haplotype
frequencies are >= 0. This script reports the feasible bounding box numerically
and saves a shaded-region figure for several s values.

Outputs: outputs/fisher_geometry/feasible_domain.png
Run from the repository root:
    python fisher_geometry/05_feasible_domain.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import md_leaf as L

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs", "fisher_geometry")


def feasible_grid(sv, n=400, span=0.6):
    Ms = np.linspace(-span, span, n)
    Ds = np.linspace(-span, span, n)
    fr = L.numeric_freqs(sv, *np.meshgrid(Ms, Ds))
    mask = np.ones_like(fr[0], dtype=bool)
    for xh in fr:
        mask &= (xh >= 0)
    return Ms, Ds, mask


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    svals = [0.5, 0.35, 0.2]
    fig, axes = plt.subplots(1, len(svals), figsize=(4.2 * len(svals), 4.0))
    for ax, sv in zip(axes, svals):
        Ms, Ds, mask = feasible_grid(sv)
        ax.imshow(mask, origin="lower", extent=[Ms[0], Ms[-1], Ds[0], Ds[-1]],
                  cmap="Greens", alpha=0.6, aspect="auto")
        ax.axhline(0, color="0.5", lw=0.6); ax.axvline(0, color="0.5", lw=0.6)
        # report feasible bounding box
        idx = np.argwhere(mask)
        if len(idx):
            mlo, mhi = Ms[idx[:, 1].min()], Ms[idx[:, 1].max()]
            dlo, dhi = Ds[idx[:, 0].min()], Ds[idx[:, 0].max()]
            print(f"s={sv}: feasible M in [{mlo:.3f},{mhi:.3f}], D in [{dlo:.3f},{dhi:.3f}]")
        ax.set_title(f"feasible (M,D), s={sv}")
        ax.set_xlabel("M"); ax.set_ylabel("D")
    fig.tight_layout()
    out = os.path.join(OUTDIR, "feasible_domain.png")
    fig.savefig(out, dpi=140)
    print(f"wrote {os.path.relpath(out)}")
    print("[done] 05_feasible_domain")


if __name__ == "__main__":
    main()
