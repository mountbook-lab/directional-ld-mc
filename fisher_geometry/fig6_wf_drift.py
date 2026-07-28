"""Figure 6 - Wright-Fisher drift on the fixed-s leaf.

Formal reproduction of manuscript Figure 6 (panels (A) and (B), matching the
figure caption; an earlier draft mislabelled them A/C).

(A) One-generation neutral Wright-Fisher drift cloud at the balanced point
    (s, M, D) = (1/2, 0, 0). Multinomial sampling of 2N gametes gives a
    covariance equal to (1/2N) g^{-1} to leading order; at the balanced point
    g = diag(2, 16), so sigma_M/sigma_D = sqrt(g_DD/g_MM) = sqrt(8) = 2.83.
(B) The predicted anisotropy sqrt(g_DD/g_MM) along the central curve (M,D)=(0,0)
    as a function of s; it equals sqrt(8) at s = 1/2 and diverges as s -> 0, 1.

STATISTICS vs PLOT (kept deliberately separate):
  * statistics / asserts / sigma-ratio / covariance : the FULL 40,000 replicates
    (matching the manuscript and Section 8);
  * plotted drift cloud                              : a FIXED 3,000-point
    subsample of those replicates (seed 0), for legibility only.

The Fisher metric g comes from the shared symbolic core `md_leaf.py`.

Input : none (neutral WF sampling with a fixed seed)
Output: outputs/fisher_geometry/fig6_wf_drift.png  (raster, --dpi)
        outputs/fisher_geometry/fig6_wf_drift.pdf   (vector)
Usage : python fisher_geometry/fig6_wf_drift.py [--strict] [--dpi N]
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
from scipy.stats import chi2

import md_leaf as L

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "outputs", "fisher_geometry")
TWO_N = 1000                 # gametes sampled per generation (2N)
N_REPL = 40_000              # replicates used for ALL statistics / asserts
N_PLOT = 3_000               # fixed subsample plotted in panel (A) only
SEED = 0
SQRT8 = float(np.sqrt(8.0))
RATIO_TOL = 0.10             # |measured sigma_M/sigma_D - sqrt(8)|
COV_TOL = 0.10               # |measured/predicted diagonal covariance - 1|
EXACT_TOL = 1e-9             # |ratio(s=1/2) - sqrt(8)|
FIG_DPI = 600


def wf_cloud():
    """40,000 one-generation neutral WF transitions from the balanced point."""
    x0 = np.array([0.25, 0.25, 0.25, 0.25])          # (x11,x10,x01,x00) at balance
    rng = np.random.default_rng(SEED)
    counts = rng.multinomial(TWO_N, x0, size=N_REPL)
    x = counts / TWO_N
    pA = x[:, 0] + x[:, 1]
    pB = x[:, 0] + x[:, 2]
    D = x[:, 0] - pA * pB
    M = pA - pB
    sub = rng.choice(N_REPL, N_PLOT, replace=False)   # fixed 3,000-pt subsample
    return M, D, sub


def metric_axis_funcs():
    """Lambdified g_MM, g_DD on the central curve (evaluated at M=D=0)."""
    gMM, gMD, gDD = L.metric_components()
    return (sp.lambdify(L.s, gMM.subs({L.M: 0, L.D: 0}), "numpy"),
            sp.lambdify(L.s, gDD.subs({L.M: 0, L.D: 0}), "numpy"))


def main():
    ap = argparse.ArgumentParser(description="Figure 6 (Wright-Fisher drift) reproduction")
    ap.add_argument("--strict", action="store_true", help="exit(1) on any failed check")
    ap.add_argument("--dpi", type=int, default=FIG_DPI, help=f"raster dpi (default {FIG_DPI})")
    args = ap.parse_args()
    os.makedirs(OUTDIR, exist_ok=True)

    # ---- statistics on the FULL 40,000 replicates ----
    M, D, sub = wf_cloud()
    varM, varD = float(M.var(ddof=1)), float(D.var(ddof=1))
    sigM, sigD = np.sqrt(varM), np.sqrt(varD)
    ratio = sigM / sigD
    # predicted covariance (1/2N) g^{-1}; balanced g = diag(2,16)
    inv2N = 1.0 / TWO_N
    predVarM = inv2N * 0.5        # (1/2N) * (g^{-1})_MM = (1/2N)*(1/2)
    predVarD = inv2N * (1.0 / 16) # (1/2N) * (g^{-1})_DD = (1/2N)*(1/16)
    covM_ratio = varM / predVarM
    covD_ratio = varD / predVarD
    # theoretical 95% probability ellipse of (1/2N) g^{-1} (diagonal at balance):
    # Mahalanobis^2 = M^2/predVarM + D^2/predVarD ~ chi^2_2
    chi2_95 = float(chi2.ppf(0.95, df=2))          # ~5.991
    k95 = float(np.sqrt(chi2_95))                  # ~2.448 radius scale
    d2 = M**2 / predVarM + D**2 / predVarD          # full 40,000 replicates
    frac_in95 = float(np.mean(d2 <= chi2_95))

    # ---- panel (B): anisotropy along the central curve ----
    gMM0, gDD0 = metric_axis_funcs()
    s_line = np.linspace(0.02, 0.98, 500)
    aniso = np.sqrt(gDD0(s_line) / gMM0(s_line))
    ratio_half = float(np.sqrt(gDD0(0.5) / gMM0(0.5)))

    # ---- figure ----
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14, 6))

    axA.scatter(M[sub], D[sub], s=3, alpha=0.18, color="#4a90d9", linewidths=0)
    t = np.linspace(0, 2 * np.pi, 400)
    # auxiliary 1-sigma ellipse (thin grey dashed)
    axA.plot(np.sqrt(predVarM) * np.cos(t), np.sqrt(predVarD) * np.sin(t),
             color="0.55", ls="--", lw=1.0)
    # main: theoretical 95% covariance contour of (1/2N) g^{-1}
    axA.plot(k95 * np.sqrt(predVarM) * np.cos(t), k95 * np.sqrt(predVarD) * np.sin(t),
             color="black", lw=2.2)
    axA.set_xlim(-0.06, 0.06); axA.set_ylim(-0.022, 0.022)
    axA.set_xlabel("$M = p_A - p_B$"); axA.set_ylabel("$D$")
    axA.set_title(r"(A)  raw drift in $(M,D)$: anisotropic" "\n"
                  rf"$\sigma_M/\sigma_D = {ratio:.2f}$  "
                  rf"(predict $\sqrt{{g_{{DD}}/g_{{MM}}}} = \sqrt{{8}} = {SQRT8:.2f}$)",
                  fontsize=11)
    axA.text(0.03, 0.97,
             "black ellipse: theoretical 95% covariance contour\n"
             "(grey dashed: 1-SD)\n"
             f"statistics: {N_REPL:,} replicates  ·  plotted: fixed {N_PLOT:,}-pt\n"
             f"subsample (seed {SEED})  ·  points inside 95% ellipse: {frac_in95:.3f}",
             transform=axA.transAxes, ha="left", va="top", fontsize=8, color="0.35")

    axB.plot(s_line, aniso, color="black", lw=2.5)
    axB.axhline(SQRT8, color="0.6", ls=":", lw=1.0)
    axB.axvline(0.5, color="0.6", ls=":", lw=1.0)
    axB.annotate(r"$\sqrt{8}$ at $s = 1/2$", (0.5, SQRT8), (0.16, 3.6), fontsize=10)
    axB.set_xlim(0, 1); axB.set_ylim(0, 15)
    axB.set_xlabel(r"$s = (p_A + p_B)/2$")
    axB.set_ylabel(r"$\sqrt{g_{DD}/g_{MM}}$  on the central curve")
    axB.set_title(r"(B)  D-vs-M anisotropy increases toward rare mean frequencies" "\n"
                  r"(diverges as $s \to 0$ or $s \to 1$)", fontsize=11)

    fig.tight_layout()
    png = os.path.join(OUTDIR, "fig6_wf_drift.png")
    pdf = os.path.join(OUTDIR, "fig6_wf_drift.pdf")
    fig.savefig(png, dpi=args.dpi); fig.savefig(pdf)
    plt.close(fig)
    print(f"wrote {os.path.relpath(png)} (dpi={args.dpi}) and .pdf")

    # ---- verification (on the full 40,000 replicates) ----
    checks = [
        (f"sigma_M/sigma_D == sqrt(8) [{N_REPL:,} reps]",
         abs(ratio - SQRT8) < RATIO_TOL, f"{ratio:.4f} vs {SQRT8:.4f}"),
        ("Var(M) matches (1/2N) g^-1_MM", abs(covM_ratio - 1) < COV_TOL,
         f"measured/predicted = {covM_ratio:.4f}"),
        ("Var(D) matches (1/2N) g^-1_DD", abs(covD_ratio - 1) < COV_TOL,
         f"measured/predicted = {covD_ratio:.4f}"),
        ("central-curve ratio(s=1/2) == sqrt(8)", abs(ratio_half - SQRT8) < EXACT_TOL,
         f"{ratio_half:.6f} vs {SQRT8:.6f}"),
        (f"~95% of {N_REPL:,} points inside the 95% ellipse",
         abs(frac_in95 - 0.95) < 0.02, f"{frac_in95:.4f} vs 0.95"),
    ]
    print("\nEXPECTED vs OBSERVED:")
    all_ok = True
    for name, ok, detail in checks:
        all_ok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:44s} {detail}")
    print(f"\nOVERALL: {'ALL PASS' if all_ok else 'SOME FAILED'}")
    if args.strict and not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
