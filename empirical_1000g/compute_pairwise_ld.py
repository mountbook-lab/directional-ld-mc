"""STEP 1 - build the per-pair LD table (the shared intermediate for §3).

Reuses the direct haplotype-counting engine (mc_common.quants) on the pooled
1000G Phase 3 panel (all 2,504 individuals = 5,008 haplotypes, 5 super-pops).
For every within-region SNP pair within DIST_CAP, writes one row to
data/empirical_pairs.csv. The figure (figure1_scatter.py) and the §3.2/3.3/3.5
statistics (stats_empirical.py) read this table; §3.4 (section34_auroc.py)
recomputes from the haplotype matrix because it needs the signed conditionals.

No EM, no invented numbers.

Input : data/H_all.npz            (built by fetch_1000g.py)
Output: data/empirical_pairs.csv  (region,pos_i,pos_j,dist,pA,pB,MAF_rarer,
                                    r2,Dp,absC,absDelta,nested)
Usage : python empirical_pairs.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import mc_common

REPO = Path(__file__).resolve().parents[1]  # repo root (script lives in empirical_1000g/)
NPZ = REPO / "data" / "H_all.npz"
OUT_CSV = REPO / "data" / "empirical_pairs.csv"

DIST_CAP = 100_000       # max inter-SNP distance (bp); MHC has long-range LD - raise to explore
NESTED_TOL = 0.05        # |S_A \ S_B| / |S_A| <= tol  -> A nested in B


def compute_pairs(H, POS, REGION):
    """One row per within-region SNP pair with inter-SNP distance <= DIST_CAP."""
    nhap = H.shape[1]
    frames = []
    for region in pd.unique(REGION):
        sel = np.where(REGION == region)[0]
        pos = POS[sel]
        order = np.argsort(pos, kind="stable")
        pos = pos[order]
        Hr = H[sel][order]
        Hf = Hr.astype(np.float32)              # fast BLAS gemv
        nA = Hr.sum(axis=1).astype(np.float64)  # allele-1 count per SNP
        m = Hr.shape[0]

        cols = {k: [] for k in
                ("pos_i", "pos_j", "dist", "pA", "pB", "MAF_rarer",
                 "r2", "Dp", "absC", "absDelta", "nested")}
        f32 = np.float32
        for i in range(m - 1):
            hi = np.searchsorted(pos, pos[i] + DIST_CAP, side="right")
            j0 = i + 1
            if hi <= j0:
                continue
            ai = Hf[i]
            xAB = (Hf[j0:hi] @ ai) / nhap
            pAi = nA[i] / nhap
            pBj = nA[j0:hi] / nhap
            xAb = pAi - xAB
            xaB = pBj - xAB
            xab = 1.0 - xAB - xAb - xaB
            q = mc_common.quants([xAB, xAb, xaB, xab])

            mafA = min(pAi, 1.0 - pAi)
            mafB = np.minimum(pBj, 1.0 - pBj)
            maf_rarer = np.minimum(mafA, mafB)
            with np.errstate(divide="ignore", invalid="ignore"):
                a_in_b = np.where(pAi > 0, xAb / pAi, 1.0) <= NESTED_TOL
                b_in_a = np.where(pBj > 0, xaB / pBj, 1.0) <= NESTED_TOL
            nested = a_in_b | b_in_a

            k = hi - j0
            cols["pos_i"].append(np.full(k, pos[i], dtype=np.int32))
            cols["pos_j"].append(pos[j0:hi].astype(np.int32))
            cols["dist"].append((pos[j0:hi] - pos[i]).astype(np.int32))
            cols["pA"].append(np.full(k, pAi, dtype=f32))
            cols["pB"].append(pBj.astype(f32))
            cols["MAF_rarer"].append(maf_rarer.astype(f32))
            cols["r2"].append(q["r2"].astype(f32))
            cols["Dp"].append(q["Dp"].astype(f32))
            cols["absC"].append(np.abs(q["C"]).astype(f32))
            cols["absDelta"].append(np.abs(q["Delta"]).astype(f32))
            cols["nested"].append(nested)

        df = pd.DataFrame({k: np.concatenate(v) for k, v in cols.items()})
        df.insert(0, "region", region)
        frames.append(df)
        print(f"  [{region}] {m:,} SNPs -> {len(df):,} pairs (dist<={DIST_CAP//1000} kb)")
    return pd.concat(frames, ignore_index=True)


def main():
    print("loading", NPZ.name, "...")
    z = np.load(NPZ, allow_pickle=False)
    H, POS, REGION, supcol = z["H"], z["POS"], z["REGION"], z["supcol"]
    sup = {str(k): int(v) for k, v in pd.Series(supcol).value_counts().sort_index().items()}
    print(f"  H={H.shape}  haplotypes={H.shape[1]:,}  super-pops={sup}")

    print(f"\nbuilding per-pair table (pooled, DIST_CAP={DIST_CAP//1000} kb) ...")
    df = compute_pairs(H, POS, REGION)
    total = len(df)
    per_region = {str(k): int(v) for k, v in df["region"].value_counts().items()}
    print(f"  TOTAL pairs: {total:,}   per-region: {per_region}")
    df.to_csv(OUT_CSV, index=False, float_format="%.6g", chunksize=2_000_000)
    print(f"  wrote {OUT_CSV.relative_to(REPO)}  ({OUT_CSV.stat().st_size/1e9:.2f} GB)")


if __name__ == "__main__":
    main()
