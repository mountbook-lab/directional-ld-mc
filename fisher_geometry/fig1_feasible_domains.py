"""Figure 1 - feasible domains of the fixed-s (M, D) leaf.

Formal reproduction of manuscript Figure 1. For s in {0.2, 0.3, 0.4, 0.5} the
exact non-negative-haplotype domain in (M, D) coordinates is shaded, with the
four vanishing-haplotype boundary curves, the M = 0 / D = 0 reference lines, and
the D_max / D_min extremes at M = 0.

All geometry reuses the shared symbolic core `md_leaf.py` (haplotype
frequencies), so the four boundary curves below are the exact algebraic bounds
   x11 >= 0 : D >= M^2/4 - s^2
   x00 >= 0 : D >= M^2/4 - (1-s)^2
   x10 >= 0 : D <= s(1-s) + M/2 + M^2/4
   x01 >= 0 : D <= s(1-s) - M/2 + M^2/4
The feasible leaf is  {(M,D) : lower(M) <= D <= upper(M)} with
   lower = M^2/4 - s^2                (x11 = 0, for s <= 1/2)
   upper = s(1-s) + M^2/4 - |M|/2     (min of x10=0, x01=0)
and is non-empty for |M| <= 2 min(s, 1-s).

Input : none (analytic; verification calls md_leaf.numeric_freqs)
Output: outputs/fisher_geometry/fig1_feasible_domains.png  (raster, --dpi)
        outputs/fisher_geometry/fig1_feasible_domains.pdf   (vector)
Usage : python fisher_geometry/fig1_feasible_domains.py [--strict] [--dpi N]
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import md_leaf as L

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "outputs", "fisher_geometry")
S_VALUES = [0.2, 0.3, 0.4, 0.5]
NGRID = 400                 # per-axis grid used ONLY for shading + verification
FEAS_TOL = 1e-9             # haplotype frequency >= -FEAS_TOL counts as feasible
FIG_DPI = 600               # raster resolution (override: --dpi)

# curve colors (match the manuscript legend)
COL = {"x11": "tab:red", "x00": "tab:blue", "x10": "tab:green", "x01": "tab:orange"}


# --------------------------------------------------------------------------- #
# Exact boundary curves and feasible envelope (from md_leaf parametrization)
# --------------------------------------------------------------------------- #
def curve_x11(sv, Mv):  # x11 = 0
    return Mv**2 / 4 - sv**2

def curve_x00(sv, Mv):  # x00 = 0
    return Mv**2 / 4 - (1 - sv)**2

def curve_x10(sv, Mv):  # x10 = 0
    return sv * (1 - sv) + Mv / 2 + Mv**2 / 4

def curve_x01(sv, Mv):  # x01 = 0
    return sv * (1 - sv) - Mv / 2 + Mv**2 / 4

def lower_bound(sv, Mv):
    return np.maximum(curve_x11(sv, Mv), curve_x00(sv, Mv))

def upper_bound(sv, Mv):
    return np.minimum(curve_x10(sv, Mv), curve_x01(sv, Mv))


def panel(ax, sv):
    m_lim = 2 * min(sv, 1 - sv)                    # feasible/marginal M extent
    top = curve_x10(sv, m_lim)                     # highest boundary value shown
    bot = curve_x00(sv, 0.0)                       # lowest boundary value shown
    Mline = np.linspace(-m_lim, m_lim, 1000)

    # shaded exact feasible region
    lo, hi = lower_bound(sv, Mline), upper_bound(sv, Mline)
    ax.fill_between(Mline, lo, hi, where=(hi >= lo),
                    color="0.8", alpha=0.6, zorder=1,
                    label="feasible" if sv == S_VALUES[0] else None)

    # four vanishing-haplotype boundary curves
    ax.plot(Mline, curve_x11(sv, Mline), color=COL["x11"], lw=1.4, label="$x_{11}=0$")
    ax.plot(Mline, curve_x00(sv, Mline), color=COL["x00"], lw=1.4, label="$x_{00}=0$")
    ax.plot(Mline, curve_x10(sv, Mline), color=COL["x10"], lw=1.4, label="$x_{10}=0$")
    ax.plot(Mline, curve_x01(sv, Mline), color=COL["x01"], lw=1.4, label="$x_{01}=0$")

    # feasible outline (binding segments)
    ax.plot(Mline, lo, color="#5b2a2a", lw=1.8, zorder=3)
    ax.plot(Mline, hi, color="#2a4d2a", lw=1.8, zorder=3)

    # reference lines
    ax.axvline(0, color="0.5", ls=":", lw=0.8, zorder=2)
    ax.axhline(0, color="0.5", ls=":", lw=0.8, zorder=2)
    ax.plot(0, 0, "ko", ms=4, zorder=4)

    # D_max / D_min at M = 0
    d_max = sv * (1 - sv)          # upper(0)
    d_min = -sv**2                 # lower(0)  (= curve_x11 at M=0, s<=1/2)
    ax.plot(0, d_max, "^", color="red", ms=7, zorder=5)
    ax.annotate(f"$D_{{max}}={d_max:.3f}$", (0, d_max), (6, -2),
                textcoords="offset points", fontsize=7, va="top")
    ax.plot(0, d_min, "v", color="blue", ms=7, zorder=5)
    ax.annotate(f"$D_{{min}}={d_min:.3f}$", (0, d_min), (6, 0),
                textcoords="offset points", fontsize=7, va="center")

    # small curve tags on the right (as in the reference)
    ax.text(m_lim * 0.72, upper_bound(sv, m_lim * 0.72) + 0.01, "$x_{01}=0$",
            color=COL["x01"], fontsize=7)
    ax.text(m_lim * 0.72, curve_x11(sv, m_lim * 0.72) - 0.005, "$x_{11}=0$",
            color=COL["x11"], fontsize=7, va="top")

    ax.set_xlim(-m_lim, m_lim)
    ax.set_ylim(bot - 0.05, top + 0.05)
    ax.set_title(rf"$s = {sv}$  ($p_A = s + M/2,\ p_B = s - M/2$)", fontsize=10)
    ax.set_xlabel("$M = p_A - p_B$")
    ax.set_ylabel("$D$")
    ax.legend(loc="best", fontsize=7, framealpha=0.9)
    return d_max, d_min


# --------------------------------------------------------------------------- #
# Verification
# --------------------------------------------------------------------------- #
def verify():
    checks = []  # (name, ok, detail)
    for sv in S_VALUES:
        m_lim = 2 * min(sv, 1 - sv)
        Ms = np.linspace(-m_lim, m_lim, NGRID)
        Ds = np.linspace(curve_x00(sv, 0.0) - 0.05, curve_x10(sv, m_lim) + 0.05, NGRID)
        MM, DD = np.meshgrid(Ms, Ds)
        inside = (DD >= lower_bound(sv, MM)) & (DD <= upper_bound(sv, MM))
        fr = L.numeric_freqs(sv, MM, DD)
        worst = min(float(np.min(xh[inside])) for xh in fr)   # min haplotype freq inside
        ok = worst >= -FEAS_TOL
        checks.append((f"s={sv}: min haplotype freq in shaded region", ok,
                       f"{worst:.3e} (>= -{FEAS_TOL:g})"))
        # extremes match closed form
        ok2 = abs(upper_bound(sv, np.array([0.0]))[0] - sv * (1 - sv)) < 1e-12
        ok3 = abs(lower_bound(sv, np.array([0.0]))[0] - (-sv**2)) < 1e-12
        checks.append((f"s={sv}: D_max == s(1-s) and D_min == -s^2", ok2 and ok3,
                       f"D_max={sv*(1-sv):.3f}, D_min={-sv**2:.3f}"))
    return checks


def main():
    ap = argparse.ArgumentParser(description="Figure 1 (feasible domains) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()

    os.makedirs(OUTDIR, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.5))
    for ax, sv in zip(axes.ravel(), S_VALUES):
        panel(ax, sv)
    fig.suptitle("Feasible domain of $(M, D)$ for fixed $s$\n"
                 r"(shaded = all haplotype frequencies $\geq 0$)",
                 fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    png = os.path.join(OUTDIR, "fig1_feasible_domains.png")
    pdf = os.path.join(OUTDIR, "fig1_feasible_domains.pdf")
    fig.savefig(png, dpi=args.dpi)
    fig.savefig(pdf)                    # vector
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    checks = verify()
    print("\nEXPECTED vs OBSERVED (feasibility of every shaded point):")
    all_ok = True
    for name, ok, detail in checks:
        all_ok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:52s} {detail}")
    print(f"\nOVERALL: {'ALL PASS' if all_ok else 'SOME FAILED'}")
    if args.strict and not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
