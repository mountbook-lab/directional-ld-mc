# directional-ld-mc

Empirical analysis for §3 of the directional-LD manuscript
("Formation, persistence, and breakdown of directional LD topology…").

Two-locus LD measures (r², Lewontin's D′, and the structural component
**|C| = |D·(1/p_B − 1/p_A)|**) computed by **direct haplotype counting** (no EM)
on phased 1000 Genomes Phase 3 data, for the MHC and NEGR1 regions. The analysis
shows that r² and |C| are *not* inversely correlated but obey a structural
**ceiling** (r² ≤ MAF_rarer/MAF_other), and that **|D′| — not r²** — detects
nested carrier sets.

## Pipeline (run order)

| # | Script | Manuscript | Reads → Writes |
|---|--------|-----------|----------------|
| 0 | `fetch_1000g.py` | Methods / data | 1000G FTP → `data/H_all.npz` (MHC + NEGR1, MAF≥0.01) |
| 1 | `empirical_pairs.py` | §3 table | `data/H_all.npz` → `data/empirical_pairs.csv` (per-pair, ≤100 kb) |
| 2 | `stats_empirical.py` | §3.2 / §3.3 / §3.5 | `empirical_pairs.csv` → `results/stats_empirical_summary.txt` |
| 3 | `figure1_scatter.py` | Figure 1 | `empirical_pairs.csv` → `figures/fig1_empirical_scatter.png/.pdf` |
| 4 | `section34_auroc.py` | §3.4 | `data/H_all.npz` → `results/section34_auroc_table.csv` |
| – | `mc_common.py` | — | shared LD-metric engine (imported by 1, 4) |

§3.4 recomputes from the haplotype matrix (not the CSV) because the AUROC of the
conditional score max(P(B|A),P(A|B)) needs the signed haplotype counts that the
CSV does not store.

```bash
pip install -r requirements.txt          # python deps
# system deps: htslib (tabix, bgzip), bcftools, wget
python fetch_1000g.py                     # ~2.2 GB download + build H_all.npz
python empirical_pairs.py                 # builds the 15 GB per-pair table
python stats_empirical.py                 # §3.2 / §3.3 / §3.5
python figure1_scatter.py                 # Figure 1
python section34_auroc.py                 # §3.4 AUROC table
```

## Regions (GRCh37)
- **MHC**   chr6:29,700,000–33,100,000
- **NEGR1** chr1:71,500,000–73,000,000

Pooled panel: all 2,504 individuals = 5,008 haplotypes (AFR/EUR/EAS/SAS/AMR);
biallelic SNPs at MAF ≥ 0.01; within-region pairs ≤ 100 kb apart →
**156,604,320** pairs (MHC 154,804,848; NEGR1 1,799,472).

## Two caveats baked into the text
- **§3.3 is a ceiling, not an inverse correlation.** Spearman(r²,|C|) is
  *positive* (+0.39 overall, +0.66 within D′=1); what descends with r² is the
  *upper envelope* of |C|. See `reports/fig1_section3.3_caption.md`.
- **§3.4 max(P(B|A),P(A|B)) AUROC = 1.0 is definitional** (the nested label *is*
  that score thresholded at 0.95), so it is a sanity anchor, not a predictor. The
  substantive result is |D′| (0.90–0.92) ≫ r²/|C| (~0.5–0.6). See
  `reports/section34_auroc.md`.

## Data availability
No raw or controlled-access data is redistributed. All inputs are public 1000
Genomes Phase 3 resources downloaded by `fetch_1000g.py`. Large artifacts
(`data/*.vcf.gz`, `data/H_all.npz`, `data/empirical_pairs.csv`, figures) are
git-ignored and regenerable.
