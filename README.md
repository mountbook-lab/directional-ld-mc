# directional-ld-mc

Code for the directional-LD manuscript
("Formation, persistence, and breakdown of directional LD topology…").

Two-locus LD measures (r², Lewontin's D′, and the structural component
**|C| = |D·(1/p_B − 1/p_A)|**) computed by **direct haplotype counting** (no EM).
**§3** is the empirical analysis on 1000 Genomes Phase 3 (MHC + NEGR1); **§4** is
the Wright–Fisher simulation of carrier-set topology dynamics; the **animations**
visualise trajectories on the Fisher haplotype simplex. The work shows that r²
and |C| are *not* inversely correlated but obey a structural **ceiling**
(r² ≤ MAF_rarer/MAF_other), and that **|D′| — not r²** — detects nested carrier
sets, which then *form / stay visible / break* as distinct evolutionary modes.

```bash
pip install -r requirements.txt   # numpy pandas scipy scikit-learn matplotlib Pillow
# system deps (Section 3 only): htslib (tabix, bgzip), bcftools, wget
```

## Section 3 — empirical LD measures (1000G Phase 3)

| # | Script | Manuscript | Reads → Writes |
|---|--------|-----------|----------------|
| 0 | `fetch_1000g.py` | Methods / data | 1000G FTP → `data/H_all.npz` (MHC + NEGR1, MAF≥0.01) |
| 1 | `empirical_pairs.py` | §3 table | `data/H_all.npz` → `data/empirical_pairs.csv` (per-pair, ≤100 kb) |
| 2 | `stats_empirical.py` | §3.2 / §3.3 / §3.5 | `empirical_pairs.csv` → `results/stats_empirical_summary.txt` |
| 3 | `figure1_scatter.py` | Figure 1 | `empirical_pairs.csv` → `figures/fig1_empirical_scatter.png/.pdf` |
| 4 | `section34_auroc.py` | §3.4 | `data/H_all.npz` → `results/section34_auroc_table.csv` |

```bash
python fetch_1000g.py      # ~2.2 GB download + build H_all.npz
python empirical_pairs.py  # builds the 15 GB per-pair table
python stats_empirical.py  # §3.2 / §3.3 / §3.5
python figure1_scatter.py  # Figure 1
python section34_auroc.py  # §3.4 AUROC table  (recomputes from H_all.npz: the
                           #   max(P(B|A),P(A|B)) AUROC needs signed counts the CSV drops)
```

## Section 4 — Wright–Fisher carrier-set dynamics + Figure 2

Pure simulation (no input data). `wf_engine.py` is the shared 4-haplotype WF
engine; each mode script prints its §4 table and saves a panel; `fig2_three_modes`
draws the hero figure.

| Script | Manuscript | Writes |
|--------|-----------|--------|
| `wf_engine.py` | — | shared WF engine (imported by the four below) |
| `mode1_formation.py` | §4 formation | `figures/mode1_formation.png` + stdout table |
| `mode2_visibility.py` | §4 visibility | `figures/mode2_visibility.png` + stdout table |
| `mode3_breaking.py` | §4 breaking | `figures/mode3_breaking.png` + stdout table |
| `fig2_three_modes.py` | **Figure 2** | `figures/fig2_three_modes.png` |

```bash
python mode1_formation.py   # formation: nested topology persists at low r, peels at high r
python mode2_visibility.py  # visibility: |D'| held =1 while r² moves under selection
python mode3_breaking.py    # breaking: recombination pulse / admixture drops |D'|
python fig2_three_modes.py  # Figure 2 (simplex + measure-plane + time series)
```

## Animations (GIF) + supplementary

| Script | Writes | Notes |
|--------|--------|-------|
| `sim_time.py` | `figures/sim_time.gif` | simulated time-course on the simplex (self-contained) |
| `sim_mc.py` | `figures/sim_mc.gif` | simulated trajectory; uses simplex helpers from `mc_common` |
| `region_real.py` | `figures/region_real.gif` | real MHC/NEGR1 from `data/H_all.npz` |
| `real_mc.py` | `figures/real_mc.gif` | real-data trajectory; uses simplex helpers from `mc_common` |
| `curl_overestimate.py` | `figures/curl_overestimate.png` | supplementary: curl-based \|C\| overestimate |

GIFs require Pillow. `sim_mc.py` / `real_mc.py` import `V, LAB, to3d, g2_step`
from `mc_common` (Fisher-simplex geometry + a changepoint helper); these are
additive helpers that sit alongside the §3 `quants()` engine.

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
