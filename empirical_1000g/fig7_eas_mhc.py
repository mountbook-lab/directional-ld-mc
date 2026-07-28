"""Figure 7 (EAS MHC subset) — formal reproduction.

Regenerates the EAS super-population MHC illustration of the rare-common blind
spot: pairs embedded on the Fisher 3-sphere (square-root embedding) colored by
|D'|, and, among complete-LD boundary pairs, |C| versus r^2 colored by the mean
allele frequency s. Every LD quantity comes from the single mc_common.quants()
engine so this section agrees exactly with the rest of the repository.

Fixed analysis definition (see empirical_1000g/README.md for the full spec):
  * super-population   : EAS (1,008 haplotypes)
  * region             : MHC, chr6:29,700,000-33,100,000 (GRCh37; from config)
  * SNP filter         : biallelic, EAS minor-allele frequency >= 0.01
  * pair filter        : within-region, inter-SNP distance <= 100 kb
  * allele coding      : each locus folded to its EAS minor allele (see README)
  * boundary pairs     : |D'| >= 0.999  (with direct counting this coincides with
                         exact |D'| == 1; both counts are reported separately)

All summary statistics are computed on the FULL eligible pair set. The random
subsample (SEED / FIG_SUBSAMPLE) is used ONLY for plotting the figures and never
enters any reported statistic or verification value.

Input : data/H_all.npz              (built by empirical_1000g/fetch_1000g.py)
        config/regions_grch37.tsv    (MHC region bounds)
Output: figures/fig7_eas_mhc.png / .pdf
        figures/fig7_eas_mhc_r2_dprime_diagnostic.png   (auxiliary diagnostic)
        results/fig7_eas_mhc_summary.txt
        results/fig7_eas_mhc_boundary_envelope.csv

Usage : python empirical_1000g/fig7_eas_mhc.py            # soft verification
        python empirical_1000g/fig7_eas_mhc.py --strict   # exit(1) on any FAIL
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers 3d projection)
import numpy as np

import mc_common

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
REPO = Path(__file__).resolve().parents[1]      # repo root (script in empirical_1000g/)
NPZ = REPO / "data" / "H_all.npz"
REGIONS_TSV = REPO / "empirical_1000g" / "config" / "regions_grch37.tsv"
FIGDIR = REPO / "figures"
RESDIR = REPO / "results"

SUPERPOP = "EAS"
REGION = "MHC"
MAF_MIN = 0.01
DIST_CAP = 100_000          # bp; max inter-SNP distance
DP_BOUNDARY = 0.999         # |D'| >= DP_BOUNDARY  -> "boundary pair"
DP_STRICT = 1.0 - 1e-9      # exact |D'| == 1 (floating-point strict)

FIG_SUBSAMPLE = 60_000      # pairs drawn for plotting only
SEED = 0                    # RNG seed for the plotting subsample only
FIG_DPI = 600               # raster resolution of the main figure (override: --dpi)

# r^2 envelope bin edges for the underlying summary table (boundary pairs)
ENV_EDGES = np.round(np.arange(0.0, 1.0001, 0.1), 3)

# --------------------------------------------------------------------------- #
# Expected verification values (EAS MHC, minor-folded, <= 100 kb) + tolerances
# --------------------------------------------------------------------------- #
EXP = {
    "n_snps": 45_511,
    "n_eligible": 129_297_460,
    "n_boundary_strict": 27_860_117,     # exact |D'| == 1
    "n_boundary_thr": 27_860_117,        # |D'| >= 0.999
    "boundary_r2_min": 0.000122,
    "boundary_r2_max": 1.000000,
    "boundary_absC_min": 0.0,
    "boundary_absC_max": 0.801980,
}
# example pairs keyed by the UNORDERED position set; metrics are exchange-invariant
EXP_EXAMPLES = {
    "rare_common": {
        "pos": frozenset((29_741_199, 29_747_389)),
        "MAF": (0.01190, 0.09325), "r2": 0.11715, "absDp": 1.0, "absC": 0.79099,
    },
    "balanced": {
        "pos": frozenset((29_700_079, 29_700_500)),
        "MAF": (0.26786, 0.26786), "r2": 1.00000, "absDp": 1.0, "absC": 0.0,
    },
}
TOL = {"count": 0, "r2": 0.01, "absC": 0.01, "absDp": 1e-6, "MAF": 0.005,
       "r2_range": 5e-4, "absC_range": 0.01}

# --------------------------------------------------------------------------- #
# Square-root (Fisher 3-sphere) embedding -> 3-D display projection
# --------------------------------------------------------------------------- #
# y_h = 2*sqrt(x_h) lies on the radius-2 sphere in R^4 (sum_h y_h^2 = 4). The
# symmetric direction (1,1,1,1) is the sphere's pole through the centroid
# x=(1/4,1/4,1/4,1/4); removing it with a fixed orthonormal (Helmert) basis of
# its complement gives stable 3-D display coordinates in which boundary pairs
# (one haplotype absent) sit on the outer shell.
_HELMERT = np.array([
    [1.0, -1.0,  0.0,  0.0],          # /sqrt(2)
    [1.0,  1.0, -2.0,  0.0],          # /sqrt(6)
    [1.0,  1.0,  1.0, -3.0],          # /sqrt(12)
])
_HELMERT /= np.linalg.norm(_HELMERT, axis=1, keepdims=True)  # -> orthonormal rows


def embed3d(fracs):
    """Map haplotype-fraction rows (N,4) to 3-D display coords (N,3)."""
    y = 2.0 * np.sqrt(np.clip(np.asarray(fracs, float), 0.0, None))
    return y @ _HELMERT.T


# --------------------------------------------------------------------------- #
# Data loading with structural (fatal) validation
# --------------------------------------------------------------------------- #
def load_data():
    if not NPZ.exists():
        sys.exit(f"FATAL: input bundle not found: {NPZ}\n"
                 f"       build it first with: python empirical_1000g/fetch_1000g.py")
    d = np.load(NPZ, allow_pickle=True)
    for k in ("H", "POS", "REGION", "CHROM", "supcol"):
        if k not in d.files:
            sys.exit(f"FATAL: key '{k}' missing from {NPZ.name} (found {d.files})")
    H, POS, REG, CHROM, SUP = d["H"], d["POS"], d["REGION"], d["CHROM"], d["supcol"]
    if H.shape[0] != POS.shape[0] or H.shape[0] != REG.shape[0] or H.shape[0] != CHROM.shape[0]:
        sys.exit(f"FATAL: row-count mismatch: H={H.shape}, POS={POS.shape}, "
                 f"REGION={REG.shape}, CHROM={CHROM.shape}")
    if H.shape[1] != SUP.shape[0]:
        sys.exit(f"FATAL: column-count mismatch: H has {H.shape[1]} haplotypes "
                 f"but supcol has {SUP.shape[0]} labels")
    if REGION not in set(REG.tolist()):
        sys.exit(f"FATAL: region '{REGION}' not present in {NPZ.name} "
                 f"(regions: {sorted(set(REG.tolist()))})")
    if SUPERPOP not in set(SUP.tolist()):
        sys.exit(f"FATAL: super-population '{SUPERPOP}' not present "
                 f"(found: {sorted(set(SUP.tolist()))})")
    return H, POS, REG, SUP


def load_region_bounds():
    """Return (chrom, start, end) for REGION from config; fatal if undefined."""
    if not REGIONS_TSV.exists():
        sys.exit(f"FATAL: region definition file not found: {REGIONS_TSV}")
    with open(REGIONS_TSV) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: header.index(name) for name in ("region", "chrom", "start", "end")}
        for line in fh:
            row = line.rstrip("\n").split("\t")
            if row and row[idx["region"]] == REGION:
                return row[idx["chrom"]], int(row[idx["start"]]), int(row[idx["end"]])
    sys.exit(f"FATAL: region '{REGION}' is not defined in {REGIONS_TSV.name}")


# --------------------------------------------------------------------------- #
# Build the EAS MHC minor-folded SNP matrix
# --------------------------------------------------------------------------- #
def build_matrix(H, POS, REG, SUP, bounds):
    _, r_start, r_end = bounds
    reg_mask = (REG == REGION)
    Hm = H[reg_mask]
    pos = POS[reg_mask]
    in_bounds = (pos >= r_start) & (pos <= r_end)
    if not in_bounds.all():
        n_out = int((~in_bounds).sum())
        print(f"  note: {n_out} '{REGION}' SNPs fall outside config bounds "
              f"[{r_start:,}-{r_end:,}] and are dropped")
    Hm, pos = Hm[in_bounds], pos[in_bounds]

    eas = (SUP == SUPERPOP)
    He = Hm[:, eas]
    ne = int(He.shape[1])
    p = He.mean(1)                                   # EAS ALT-allele frequency
    keep = np.minimum(p, 1.0 - p) >= MAF_MIN         # EAS MAF filter
    He, pos, p = He[keep], pos[keep], p[keep]

    # fold each locus to its EAS minor allele: tracked allele "1" := minor allele
    fold = p > 0.5
    He = np.where(fold[:, None], 1 - He, He).astype(np.int8)
    p = np.where(fold, 1.0 - p, p)                    # now p = EAS MAF in (0, 0.5]

    order = np.argsort(pos, kind="stable")
    return He[order], pos[order], p[order], ne


# --------------------------------------------------------------------------- #
# Passes over eligible within-region pairs (<= DIST_CAP)
# --------------------------------------------------------------------------- #
def count_eligible(pos):
    """Fast count of within-region pairs with dist <= DIST_CAP (no LD math)."""
    m = len(pos)
    hi = np.searchsorted(pos, pos + DIST_CAP, side="right")
    # pairs for anchor i are (i+1 .. hi[i]-1)
    per = np.maximum(hi - (np.arange(m) + 1), 0)
    return int(per.sum())


def main_pass(He, pos, p, ne, sample_idx):
    """One heavy pass: full statistics + boundary store + plotting subsample.

    Returns a dict with counts, ranges, boundary arrays, and the subsample of
    eligible pairs (haplotype fractions + |D'|) selected by global index.
    """
    m = len(pos)
    n_eligible = 0
    n_bnd_strict = 0
    n_bnd_thr = 0
    r2_min, r2_max = np.inf, -np.inf
    c_min, c_max = np.inf, -np.inf

    bnd_r2, bnd_c, bnd_s = [], [], []          # boundary (|D'|>=0.999) triples
    sub_fr, sub_dp = [], []                    # subsample fracs / |D'| for panel A

    base = 0                                   # running global eligible index
    si = 0                                     # cursor into sorted sample_idx
    nsel = len(sample_idx)

    for i in range(m):
        hi = np.searchsorted(pos, pos[i] + DIST_CAP, side="right")
        j0 = i + 1
        L = hi - j0
        if L <= 0:
            continue
        Ai = He[i]
        Bj = He[j0:hi]
        xAB = (Ai[None, :] & Bj).sum(1).astype(np.float64) / ne
        pA = float(p[i])
        pB = p[j0:hi].astype(np.float64)
        fr = [xAB, pA - xAB, pB - xAB, 1.0 - (pA + pB - xAB)]
        Q = mc_common.quants(fr)
        r2 = Q["r2"]; Dp = Q["Dp"]; absC = np.abs(Q["C"])
        fin = np.isfinite(r2)

        n_eligible += int(L)
        strict = (Dp >= DP_STRICT) & fin
        thr = (Dp >= DP_BOUNDARY) & fin
        n_bnd_strict += int(strict.sum())
        n_bnd_thr += int(thr.sum())

        if thr.any():
            r2b = r2[thr]; cb = absC[thr]
            sb = 0.5 * (pA + pB[thr])
            r2_min = min(r2_min, float(np.nanmin(r2b)))
            r2_max = max(r2_max, float(np.nanmax(r2b)))
            c_min = min(c_min, float(np.nanmin(cb)))
            c_max = max(c_max, float(np.nanmax(cb)))
            bnd_r2.append(r2b.astype(np.float32))
            bnd_c.append(cb.astype(np.float32))
            bnd_s.append(sb.astype(np.float32))

        # plotting subsample of eligible pairs, selected by global index
        if si < nsel:
            lo = si
            hi_s = lo + np.searchsorted(sample_idx[lo:], base + L, side="left")
            if hi_s > lo:
                local = sample_idx[lo:hi_s] - base
                fr_sel = np.column_stack([xAB[local], (pA - xAB)[local],
                                          (pB - xAB)[local],
                                          (1.0 - (pA + pB[local] - xAB[local]))])
                sub_fr.append(fr_sel.astype(np.float32))
                sub_dp.append(Dp[local].astype(np.float32))
                si = hi_s
        base += int(L)

    return {
        "n_eligible": n_eligible,
        "n_boundary_strict": n_bnd_strict,
        "n_boundary_thr": n_bnd_thr,
        "boundary_r2_min": r2_min, "boundary_r2_max": r2_max,
        "boundary_absC_min": c_min, "boundary_absC_max": c_max,
        "bnd_r2": np.concatenate(bnd_r2) if bnd_r2 else np.empty(0, np.float32),
        "bnd_c": np.concatenate(bnd_c) if bnd_c else np.empty(0, np.float32),
        "bnd_s": np.concatenate(bnd_s) if bnd_s else np.empty(0, np.float32),
        "sub_fr": np.concatenate(sub_fr) if sub_fr else np.empty((0, 4), np.float32),
        "sub_dp": np.concatenate(sub_dp) if sub_dp else np.empty(0, np.float32),
    }


def lookup_pair(He, pos, p, ne, pos_a, pos_b):
    """Exact by-coordinate lookup; order-independent (metrics are invariant)."""
    ia = np.where(pos == pos_a)[0]
    ib = np.where(pos == pos_b)[0]
    if len(ia) == 0 or len(ib) == 0:
        return None
    i, j = int(ia[0]), int(ib[0])
    xAB = float((He[i] & He[j]).sum()) / ne
    pA, pB = float(p[i]), float(p[j])
    Q = mc_common.quants([xAB, pA - xAB, pB - xAB, 1.0 - (pA + pB - xAB)])
    return {"pos": (int(pos[i]), int(pos[j])),
            "MAF": (round(pA, 5), round(pB, 5)),
            "r2": float(Q["r2"]), "absDp": float(Q["Dp"]),
            "absC": float(abs(Q["C"]))}


# --------------------------------------------------------------------------- #
# Envelope summary table (the source table for the figure)
# --------------------------------------------------------------------------- #
def envelope_table(r2, absC):
    rows = []
    for lo, hi in zip(ENV_EDGES[:-1], ENV_EDGES[1:]):
        m = (r2 >= lo) & (r2 < hi) if hi < 1.0 else (r2 >= lo) & (r2 <= hi)
        n = int(m.sum())
        if n:
            c = absC[m]
            rows.append((lo, hi, n, float(c.max()),
                         float(np.percentile(c, 99)), float(np.median(c))))
        else:
            rows.append((lo, hi, 0, np.nan, np.nan, np.nan))
    return rows


# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
def make_figures(res, note, dpi=FIG_DPI):
    FIGDIR.mkdir(exist_ok=True)
    # ---- main Figure 7: (A) sqrt-embedding 3-sphere, (B) |C| vs r^2 boundary --
    fig = plt.figure(figsize=(13, 5.4))
    axA = fig.add_subplot(1, 2, 1, projection="3d")
    xyz = embed3d(res["sub_fr"])
    pA = axA.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], c=res["sub_dp"],
                     cmap="viridis", s=4, alpha=0.5, vmin=0, vmax=1,
                     linewidths=0, rasterized=True)
    axA.set_title("(A) EAS MHC pairs on the Fisher 3-sphere\n"
                  "(square-root embedding, Helmert 3-D projection)",
                  loc="left", fontsize=10)
    axA.set_xlabel("h1"); axA.set_ylabel("h2"); axA.set_zlabel("h3")
    cbA = fig.colorbar(pA, ax=axA, fraction=0.03, pad=0.08)
    cbA.set_label("|D'|")

    axB = fig.add_subplot(1, 2, 2)
    # subsample boundary pairs for plotting only (fixed seed)
    rng = np.random.default_rng(SEED)
    nb = len(res["bnd_r2"])
    if nb > FIG_SUBSAMPLE:
        pick = rng.choice(nb, FIG_SUBSAMPLE, replace=False)
    else:
        pick = np.arange(nb)
    axB.axvspan(0, 0.2, color="0.85", alpha=0.6, zorder=0,
                label=r"$r^2<0.2$ (rare-common)")
    pB = axB.scatter(res["bnd_r2"][pick], res["bnd_c"][pick], c=res["bnd_s"][pick],
                     cmap="magma", s=5, alpha=0.5, vmin=0, vmax=0.5,
                     linewidths=0, rasterized=True)
    axB.set_xlabel(r"$r^2$"); axB.set_ylabel(r"$|C|$")
    axB.set_xlim(-0.02, 1.02); axB.set_ylim(-0.02, 0.85)
    axB.set_title(r"(B) boundary pairs ($|D'|\geq0.999$): $|C|$ vs $r^2$",
                  loc="left", fontsize=10)
    axB.legend(loc="upper right", fontsize=8, framealpha=0.9)
    cbB = fig.colorbar(pB, ax=axB, fraction=0.046, pad=0.02)
    cbB.set_label("mean frequency s")

    fig.suptitle(f"Figure 7 — EAS MHC subset (1000 Genomes Phase 3)   [{note}]",
                 fontsize=11, y=1.01)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGDIR / f"fig7_eas_mhc.{ext}", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote figures/fig7_eas_mhc.png/.pdf  [{note}; dpi={dpi}]")

    # ---- auxiliary diagnostic: r^2 vs |D'| (NOT the Figure 7 replacement) ----
    figd, axd = plt.subplots(figsize=(5.4, 4.6))
    axd.axvspan(0, 0.2, color="0.85", alpha=0.6, zorder=0)
    # reuse the panel-A subsample; recompute r^2 / |D'| from its fracs
    Qd = mc_common.quants([res["sub_fr"][:, k] for k in range(4)])
    axd.scatter(Qd["r2"], Qd["Dp"], c=res["sub_dp"], cmap="viridis",
                s=5, alpha=0.5, vmin=0, vmax=1, linewidths=0, rasterized=True)
    axd.set_xlabel(r"$r^2$"); axd.set_ylabel(r"$|D'|$")
    axd.set_xlim(-0.02, 1.02); axd.set_ylim(-0.02, 1.02)
    axd.set_title("Auxiliary diagnostic: r^2 vs |D'| (EAS MHC)", fontsize=9)
    figd.tight_layout()
    figd.savefig(FIGDIR / "fig7_eas_mhc_r2_dprime_diagnostic.png",
                 dpi=200, bbox_inches="tight")
    plt.close(figd)
    print("wrote figures/fig7_eas_mhc_r2_dprime_diagnostic.png  (auxiliary)")


# --------------------------------------------------------------------------- #
# Verification
# --------------------------------------------------------------------------- #
def verify(res, examples):
    """Return (lines, all_pass). Soft checks with explicit tolerances."""
    checks = []  # (name, expected, observed, ok)

    def chk(name, exp, obs, tol, integer=False):
        if integer:
            ok = abs(int(obs) - int(exp)) <= tol
        else:
            ok = abs(float(obs) - float(exp)) <= tol
        checks.append((name, exp, obs, ok))

    chk("n_snps", EXP["n_snps"], res["n_snps"], TOL["count"], integer=True)
    chk("n_eligible", EXP["n_eligible"], res["n_eligible"], TOL["count"], integer=True)
    chk("boundary strict (|D'|==1)", EXP["n_boundary_strict"],
        res["n_boundary_strict"], TOL["count"], integer=True)
    chk("boundary pairs (|D'|>=0.999)", EXP["n_boundary_thr"],
        res["n_boundary_thr"], TOL["count"], integer=True)
    chk("boundary r2 min", EXP["boundary_r2_min"], res["boundary_r2_min"], TOL["r2_range"])
    chk("boundary r2 max", EXP["boundary_r2_max"], res["boundary_r2_max"], TOL["r2_range"])
    chk("boundary |C| min", EXP["boundary_absC_min"], res["boundary_absC_min"], TOL["absC_range"])
    chk("boundary |C| max", EXP["boundary_absC_max"], res["boundary_absC_max"], TOL["absC_range"])

    for key, exp in EXP_EXAMPLES.items():
        obs = examples.get(key)
        if obs is None:
            checks.append((f"example[{key}] present", "found", "MISSING", False))
            continue
        pos_ok = frozenset(obs["pos"]) == exp["pos"]
        checks.append((f"example[{key}] positions", set(exp["pos"]), set(obs["pos"]), pos_ok))
        chk(f"example[{key}] r2", exp["r2"], obs["r2"], TOL["r2"])
        chk(f"example[{key}] |D'|", exp["absDp"], obs["absDp"], TOL["absDp"])
        chk(f"example[{key}] |C|", exp["absC"], obs["absC"], TOL["absC"])
        # MAF as an unordered pair
        maf_ok = all(min(abs(o - e) for o in obs["MAF"]) <= TOL["MAF"] for e in exp["MAF"])
        checks.append((f"example[{key}] MAF", exp["MAF"], obs["MAF"], maf_ok))

    lines = ["EXPECTED vs OBSERVED (tolerance-checked):",
             f"{'check':38s} {'expected':>18s} {'observed':>18s}  result"]
    all_pass = True
    for name, exp, obs, ok in checks:
        all_pass &= ok
        es = f"{exp:,}" if isinstance(exp, int) else str(exp)
        os_ = f"{obs:,}" if isinstance(obs, int) else (
            f"{obs:.6f}" if isinstance(obs, float) else str(obs))
        lines.append(f"{name:38s} {es:>18s} {os_:>18s}  {'PASS' if ok else 'FAIL'}")
    return lines, all_pass


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Figure 7 (EAS MHC subset) reproduction")
    ap.add_argument("--strict", action="store_true",
                    help="exit(1) if any verification check fails")
    ap.add_argument("--dpi", type=int, default=FIG_DPI,
                    help=f"raster resolution of the main figure (default {FIG_DPI})")
    args = ap.parse_args()

    print(f"loading {NPZ.name} ...")
    H, POS, REG, SUP = load_data()
    bounds = load_region_bounds()
    print(f"region {REGION} {bounds[0]}:{bounds[1]:,}-{bounds[2]:,} (GRCh37); "
          f"super-population {SUPERPOP}")

    He, pos, p, ne = build_matrix(H, POS, REG, SUP, bounds)
    n_snps = len(pos)
    print(f"EAS haplotypes = {ne}; SNPs after MAF>={MAF_MIN} + minor-fold = {n_snps:,}")

    print(f"counting eligible pairs (dist <= {DIST_CAP // 1000} kb) ...")
    n_elig = count_eligible(pos)
    print(f"eligible pairs = {n_elig:,}")

    rng = np.random.default_rng(SEED)
    k = min(FIG_SUBSAMPLE, n_elig)
    sample_idx = np.sort(rng.choice(n_elig, k, replace=False)) if n_elig else np.empty(0, int)

    print("main pass: LD metrics via mc_common.quants (full statistics) ...")
    res = main_pass(He, pos, p, ne, sample_idx)
    res["n_snps"] = n_snps

    # example pairs (exact coordinate lookup; order-independent verification)
    examples = {key: lookup_pair(He, pos, p, ne, *sorted(spec["pos"]))
                for key, spec in EXP_EXAMPLES.items()}

    # envelope summary table (boundary pairs)
    RESDIR.mkdir(exist_ok=True)
    env = envelope_table(res["bnd_r2"], res["bnd_c"])
    env_path = RESDIR / "fig7_eas_mhc_boundary_envelope.csv"
    with open(env_path, "w") as fh:
        fh.write("r2_lo,r2_hi,n,max_absC,p99_absC,median_absC\n")
        for lo, hi, n, mx, p99, med in env:
            fh.write(f"{lo:.1f},{hi:.1f},{n},{mx:.6f},{p99:.6f},{med:.6f}\n")
    print(f"wrote {env_path.relative_to(REPO)}")

    note = f"subsample {k:,} of {n_elig:,} pairs, seed={SEED}; stats on full set"
    make_figures(res, note, dpi=args.dpi)

    lines, all_pass = verify(res, examples)

    # write summary
    summ = RESDIR / "fig7_eas_mhc_summary.txt"
    with open(summ, "w") as fh:
        fh.write("Figure 7 (EAS MHC subset) — reproduction summary\n")
        fh.write("=" * 64 + "\n")
        fh.write(f"super-population : {SUPERPOP} ({ne} haplotypes)\n")
        fh.write(f"region          : {REGION} {bounds[0]}:{bounds[1]:,}-{bounds[2]:,} (GRCh37)\n")
        fh.write(f"SNP filter      : biallelic, EAS MAF >= {MAF_MIN}\n")
        fh.write(f"pair filter     : within-region, dist <= {DIST_CAP // 1000} kb\n")
        fh.write(f"allele coding   : folded to EAS minor allele\n")
        fh.write(f"boundary        : |D'| >= {DP_BOUNDARY} (strict |D'| == 1 also reported)\n")
        fh.write(f"subsample       : {k:,} pairs, seed={SEED} (plotting only; not in any stat)\n")
        fh.write("-" * 64 + "\n")
        fh.write(f"SNPs                         : {n_snps:,}\n")
        fh.write(f"eligible pairs               : {res['n_eligible']:,}\n")
        fh.write(f"boundary strict (|D'| == 1)  : {res['n_boundary_strict']:,}\n")
        fh.write(f"boundary pairs (|D'| >= .999): {res['n_boundary_thr']:,}\n")
        fh.write(f"boundary r2 range            : {res['boundary_r2_min']:.6f} .. {res['boundary_r2_max']:.6f}\n")
        fh.write(f"boundary |C| range           : {res['boundary_absC_min']:.6f} .. {res['boundary_absC_max']:.6f}\n")
        fh.write("-" * 64 + "\n")
        for key, obs in examples.items():
            fh.write(f"example[{key}]: {obs}\n")
        fh.write("-" * 64 + "\n")
        fh.write("\n".join(lines) + "\n")
        fh.write("-" * 64 + "\n")
        fh.write(f"OVERALL: {'ALL PASS' if all_pass else 'SOME FAILED'}\n")
    print(f"wrote {summ.relative_to(REPO)}")

    print("\n".join(lines))
    print(f"\nOVERALL: {'ALL PASS' if all_pass else 'SOME FAILED'}")

    if args.strict and not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
