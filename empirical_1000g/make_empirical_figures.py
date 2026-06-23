"""STEP 3 - Figure 1: 3-panel empirical LD-measure scatter.

Reads data/empirical_pairs.csv (built by empirical_pairs.py) and renders the
publication figure: (A) D' vs r2, (B) D' vs |C|, (C) r2 vs |C|, points colored
by the MAF of the rarer SNP, with the r2<0.2 rare-common band shaded in A and C.
A random subsample is plotted for legibility; the true total is reported.

Input : data/empirical_pairs.csv
Output: figures/fig1_empirical_scatter.png / .pdf
Usage : python figure1_scatter.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]  # repo root (script lives in empirical_1000g/)
CSV = REPO / "data" / "empirical_pairs.csv"
FIGDIR = REPO / "figures"
FIGDIR.mkdir(exist_ok=True)

FIG_SUBSAMPLE = 60_000
SEED = 0


def main():
    print(f"loading {CSV.name} (r2, Dp, absC, MAF_rarer) ...")
    df = pd.read_csv(CSV, usecols=["r2", "Dp", "absC", "MAF_rarer"],
                     dtype={"r2": "float32", "Dp": "float32",
                            "absC": "float32", "MAF_rarer": "float32"})
    total = len(df)
    rng = np.random.default_rng(SEED)
    if total > FIG_SUBSAMPLE:
        d = df.iloc[rng.choice(total, FIG_SUBSAMPLE, replace=False)]
        note = f"random subsample of {FIG_SUBSAMPLE:,} of {total:,} pairs"
    else:
        d = df
        note = f"all {total:,} pairs"

    c = d["MAF_rarer"].to_numpy()
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    panels = [
        ("A", d["r2"], d["Dp"], r"$r^2$", r"$D'$", True),
        ("B", d["absC"], d["Dp"], r"$|C|$", r"$D'$", False),
        ("C", d["r2"], d["absC"], r"$r^2$", r"$|C|$", True),
    ]
    sc = None
    for ax, (letter, x, y, xl, yl, shade) in zip(axes, panels):
        if shade:
            ax.axvspan(0, 0.2, color="0.85", alpha=0.6, zorder=0,
                       label=r"$r^2<0.2$ (rare-common)")
        sc = ax.scatter(x, y, c=c, cmap="viridis", s=4, alpha=0.45,
                        vmin=0, vmax=0.5, linewidths=0, rasterized=True)
        ax.set_xlabel(xl); ax.set_ylabel(yl)
        ax.set_title(f"({letter})", loc="left", fontweight="bold")
        ax.set_xlim(-0.02, 1.02)
        if letter in ("A", "B"):
            ax.set_ylim(-0.02, 1.02)
        if shade:
            ax.legend(loc="lower right", fontsize=8, framealpha=0.9)

    cbar = fig.colorbar(sc, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("MAF (rarer SNP)")
    fig.suptitle(
        f"Empirical behavior of LD measures across {total:,} SNP pairs "
        f"(1000 Genomes Phase 3, MHC + NEGR1)  [{note}]",
        fontsize=11, y=1.02)
    for ext in ("png", "pdf"):
        fig.savefig(FIGDIR / f"fig1_empirical_scatter.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote figures/fig1_empirical_scatter.png/.pdf  [{note}]")


if __name__ == "__main__":
    main()
