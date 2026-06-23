"""§3.4 extended AUROC table.

For r2-bin centers 0.20 / 0.50 / 0.80 (half-width 0.05), compute the AUROC for
predicting the nested label  |S_A \\ S_B|/|S_A| <= 0.05 (either direction)  from
five scores:
    r2, |D'|, |Delta|, max(P(B|A),P(A|B)), |C|

Stratified by MHC-only and pooled (MHC+NEGR1). Recomputed directly from
data/H_all.npz (the per-pair CSV drops the signs needed for the conditional
probabilities), reusing mc_common.quants. Pooled across all 5,008 haplotypes.

Usage: python section34_auroc.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import mc_common

REPO = Path(__file__).resolve().parents[1]  # repo root (script lives in empirical_1000g/)
NPZ = REPO / "data" / "H_all.npz"
OUT_CSV = REPO / "results" / "section34_auroc_table.csv"

DIST_CAP = 100_000
NESTED_TOL = 0.05
BIN_CENTERS = [0.20, 0.50, 0.80]
HALF = 0.05
SCORES = ["r2", "absDp", "absDelta", "maxcond", "absC"]
SCORE_LABEL = {"r2": "r2", "absDp": "|D'|", "absDelta": "|Delta|",
               "maxcond": "max(P(B|A),P(A|B))", "absC": "|C|"}
EDGES = np.array([c + s for c in BIN_CENTERS for s in (-HALF, HALF)])  # [.15,.25,.45,.55,.75,.85]


def collect(H, POS, REGION):
    """Recompute pairs; keep only those whose r2 falls in one of the 3 bins.
       Returns dict bin_center -> DataFrame(score columns + nested + is_mhc)."""
    nhap = H.shape[1]
    # per (bin) accumulators
    acc = {c: {k: [] for k in (*SCORES, "nested", "is_mhc")} for c in BIN_CENTERS}
    for region in pd.unique(REGION):
        is_mhc = (region == "MHC")
        sel = np.where(REGION == region)[0]
        pos = POS[sel]
        order = np.argsort(pos, kind="stable")
        pos = pos[order]
        Hr = H[sel][order]
        Hf = Hr.astype(np.float32)
        nA = Hr.sum(axis=1).astype(np.float64)
        m = Hr.shape[0]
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
            r2 = q["r2"]
            # which bin (if any) each pair falls in
            b = np.digitize(r2, EDGES)  # odd b (1,3,5) => inside a bin
            for bi, center in enumerate(BIN_CENTERS):
                inb = b == (2 * bi + 1)
                if not inb.any():
                    continue
                with np.errstate(divide="ignore", invalid="ignore"):
                    a_in_b = np.where(pAi > 0, xAb / pAi, 1.0) <= NESTED_TOL
                    b_in_a = np.where(pBj > 0, xaB / pBj, 1.0) <= NESTED_TOL
                    maxcond = xAB / np.minimum(pAi, pBj)
                nested = (a_in_b | b_in_a)[inb]
                d = acc[center]
                d["r2"].append(r2[inb].astype(np.float32))
                d["absDp"].append(q["Dp"][inb].astype(np.float32))
                d["absDelta"].append(np.abs(q["Delta"])[inb].astype(np.float32))
                d["maxcond"].append(maxcond[inb].astype(np.float32))
                d["absC"].append(np.abs(q["C"])[inb].astype(np.float32))
                d["nested"].append(nested)
                d["is_mhc"].append(np.full(int(inb.sum()), is_mhc))
        print(f"  [{region}] scanned {m:,} SNPs")
    out = {}
    for c in BIN_CENTERS:
        out[c] = pd.DataFrame({k: np.concatenate(v) for k, v in acc[c].items()})
    return out


def auroc_rows(binned):
    rows = []
    for center, df in binned.items():
        for stratum, mask in (("MHC", df["is_mhc"].to_numpy()),
                              ("pooled", np.ones(len(df), bool))):
            sub = df[mask]
            y = sub["nested"].to_numpy().astype(int)
            rec = {"stratum": stratum, "r2_bin_center": center,
                   "n": int(len(sub)), "n_nested": int(y.sum())}
            for s in SCORES:
                if len(sub) and 0 < y.sum() < len(sub):
                    rec[f"AUROC[{SCORE_LABEL[s]}]"] = round(float(roc_auc_score(y, sub[s])), 3)
                else:
                    rec[f"AUROC[{SCORE_LABEL[s]}]"] = float("nan")
            rows.append(rec)
    return pd.DataFrame(rows)


def main():
    z = np.load(NPZ, allow_pickle=False)
    H, POS, REGION = z["H"], z["POS"], z["REGION"]
    print(f"loaded H={H.shape}; recomputing in-bin pairs (DIST_CAP={DIST_CAP//1000} kb) ...")
    binned = collect(H, POS, REGION)
    table = auroc_rows(binned)
    table = table.sort_values(["stratum", "r2_bin_center"]).reset_index(drop=True)
    OUT_CSV.parent.mkdir(exist_ok=True)
    table.to_csv(OUT_CSV, index=False)

    pd.set_option("display.width", 200, "display.max_columns", 20)
    print("\n" + "=" * 100)
    print("§3.4  AUROC for predicting nested (|S_A\\S_B|/|S_A| <= 0.05), 5 scores")
    print("=" * 100)
    for stratum in ("MHC", "pooled"):
        print(f"\n--- {stratum} ---")
        t = table[table["stratum"] == stratum].drop(columns="stratum")
        print(t.to_string(index=False))
    print(f"\nwrote {OUT_CSV.relative_to(REPO)}")


if __name__ == "__main__":
    main()
