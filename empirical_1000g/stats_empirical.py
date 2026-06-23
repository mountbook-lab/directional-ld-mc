"""STEP 2 - §3.2 / §3.3 / §3.5 statistics from the per-pair table.

Reads data/empirical_pairs.csv in chunks (low memory; the table is ~15 GB) and
prints/saves the numbers cited in the manuscript:
  §3.2  D'=1 pairs (Dp>=0.999): n, r2 median/IQR/range, |C| median, |Delta|
        median, fraction with r2<0.2.
  §3.3  r2-vs-|C| structure: Spearman (overall and within D'=1) -- POSITIVE, not
        an inverse correlation -- plus the descending |C| envelope per r2 bin.
  §3.5  structural ceiling r2 <= MAF_rarer / MAF_other (streamed).

Input : data/empirical_pairs.csv
Output: stdout + results/stats_empirical_summary.txt
Usage : python stats_empirical.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]  # repo root (script lives in empirical_1000g/)
CSV = REPO / "data" / "empirical_pairs.csv"
OUT_TXT = REPO / "results" / "stats_empirical_summary.txt"

DPRIME_ONE = 0.999
CHUNK = 10_000_000
TOL = 1e-9


def main():
    out = []
    p = lambda s="": (print(s), out.append(s))

    r2_blocks, absC_blocks, d1_blocks, absD1_blocks = [], [], [], []
    region_counts = {}
    n_within = n_viol = n_total = 0
    max_viol = -np.inf

    print(f"streaming {CSV.name} (chunk={CHUNK:,}) ...")
    cols = ["region", "r2", "Dp", "absC", "absDelta", "pA", "pB"]
    dt = {c: "float32" for c in cols if c != "region"}
    for ch in pd.read_csv(CSV, usecols=cols, dtype=dt, chunksize=CHUNK):
        r2 = ch["r2"].to_numpy(); absC = ch["absC"].to_numpy()
        Dp = ch["Dp"].to_numpy(); pA = ch["pA"].to_numpy(); pB = ch["pB"].to_numpy()
        d1 = Dp >= DPRIME_ONE
        r2_blocks.append(r2); absC_blocks.append(absC)
        d1_blocks.append(d1); absD1_blocks.append(ch["absDelta"].to_numpy()[d1])
        for k, v in ch["region"].value_counts().items():
            region_counts[str(k)] = region_counts.get(str(k), 0) + int(v)
        # §3.5 ceiling, streamed
        mafA = np.minimum(pA, 1 - pA); mafB = np.minimum(pB, 1 - pB)
        bound = np.minimum(mafA, mafB) / np.maximum(mafA, mafB)
        viol = r2 - bound
        n_within += int(np.sum(viol <= TOL)); n_viol += int(np.sum(viol > TOL))
        max_viol = max(max_viol, float(viol.max())); n_total += len(r2)

    r2 = np.concatenate(r2_blocks); absC = np.concatenate(absC_blocks)
    d1 = np.concatenate(d1_blocks); absD1 = np.concatenate(absD1_blocks)
    del r2_blocks, absC_blocks, d1_blocks, absD1_blocks

    p("=" * 70)
    p(f"TOTAL pairs: {n_total:,}   per-region: {region_counts}")
    p("=" * 70)

    # ---- §3.2 ----
    r2_1 = r2[d1]; absC_1 = absC[d1]
    p("\n-- §3.2  D'=1 pairs (Dp>=%.3f) --" % DPRIME_ONE)
    p(f"   n = {int(d1.sum()):,}")
    p(f"   r2: median={np.median(r2_1):.4f}  IQR={np.percentile(r2_1,25):.4f}-"
      f"{np.percentile(r2_1,75):.4f}  range={r2_1.min():.4f}-{r2_1.max():.4f}")
    p(f"   |C| median={np.median(absC_1):.4f}  |Delta| median={np.median(absD1):.3e}")
    p(f"   fraction with r2<0.2 = {np.mean(r2_1 < 0.2):.4f}")

    # ---- §3.3 ----
    rho_all, _ = spearmanr(r2, absC)
    rho_d1, _ = spearmanr(r2_1, absC_1)
    p("\n-- §3.3  r2 vs |C| (POSITIVE correlation; descending ENVELOPE) --")
    p(f"   spearman(r2,|C|) overall     = {rho_all:+.4f}")
    p(f"   spearman(r2,|C|) within D'=1 = {rho_d1:+.4f}")
    p("   |C| envelope per r2 bin (the ceiling that descends with r2):")
    edges = np.linspace(0, 1, 11)
    b = np.clip(np.digitize(r2, edges) - 1, 0, len(edges) - 2)
    p(f"      {'r2_bin':>12} {'n':>14} {'max|C|':>8} {'p99|C|':>8} {'median|C|':>10}")
    for k in range(len(edges) - 1):
        m = b == k
        if m.any():
            a = absC[m]
            p(f"      [{edges[k]:.1f},{edges[k+1]:.1f}) {int(m.sum()):>14,} "
              f"{a.max():8.3f} {np.percentile(a,99):8.3f} {np.median(a):10.3f}")

    # ---- §3.5 ----
    p("\n-- §3.5  structural ceiling r2 <= MAF_rarer/MAF_other --")
    p(f"   within bound: {n_within / n_total * 100:.3f}%")
    p(f"   violations:   {n_viol:,} of {n_total:,}")
    p(f"   max violation: {max_viol:.2e}")
    p("=" * 70)

    OUT_TXT.parent.mkdir(exist_ok=True)
    OUT_TXT.write_text("\n".join(out) + "\n")
    print(f"\nwrote {OUT_TXT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
