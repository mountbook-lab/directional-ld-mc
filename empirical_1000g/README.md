# empirical_1000g/

Phased 1000 Genomes Phase 3 analyses for both manuscripts: direct two-locus
haplotype counting, carrier-set classification, fixed-`r²`-bin AUROC for STRICT
inclusion, and the rare–common `r²` ceiling check.

Run **from the repository root**, e.g. `python empirical_1000g/compute_pairwise_ld.py`.
Inputs are read from `data/` and outputs written to `data/`, `results/`, and
`figures/` at the repository root (all git-ignored).

> **Raw 1000 Genomes data are not redistributed.** Only public input data are
> used; the scripts and region definitions below let you regenerate everything.

## Obtaining the input data

`fetch_1000g.py` downloads the public 1000 Genomes Phase 3 phased VCFs for the
two regions and builds a single bundle `data/H_all.npz` (the phased haplotype
matrix, positions, region/chromosome labels, and super-population columns).

```bash
python empirical_1000g/fetch_1000g.py     # ~2.2 GB download -> data/H_all.npz
```

System dependencies for the fetch/extract step: `htslib` (`tabix`, `bgzip`),
`bcftools`, and `wget`. Expected paths (created/used under the repo root):

```text
data/full_chr6.vcf.gz(.tbi)   data/raw_MHC.vcf.gz      # MHC source / region cut
data/full_chr1.vcf.gz(.tbi)   data/raw_NEGR1.vcf.gz    # NEGR1 source / region cut
data/thousand_g/integrated_call_samples_v3.20130502.ALL.panel
data/H_all.npz                                          # built bundle (input to all analyses)
```

## Regions (GRCh37)

* **MHC**   `chr6:29,700,000–33,100,000`
* **NEGR1** `chr1:71,500,000–73,000,000`

Machine-readable: `config/regions_grch37.tsv`.

## SNP filters

* biallelic SNPs only;
* pooled MAF ≥ 0.01 (all 2,504 individuals = 5,008 haplotypes; AFR/EUR/EAS/SAS/AMR);
* within-region pairs ≤ 100 kb apart.

This yields **156,604,320** pairs (MHC 154,804,848; NEGR1 1,799,472).

## Method and computed quantities

Two-locus haplotype frequencies are obtained by **direct counting from phased
data — no EM reconstruction**. All LD measures come from the single
`mc_common.quants()` engine so every section agrees exactly. Per pair:

* `D` (Lewontin's D), `D′` (returned as `|D′|`), `r²`;
* `P(A|B)`, `P(B|A)`;
* `|C| = |D·(1/p_B − 1/p_A)|` where needed;
* carrier-set class (DISJOINT / PARTIAL / STRICT_A_in_B / STRICT_B_in_A / IDENTICAL).

## Analyses

* **Fixed-`r²`-bin AUROC** for STRICT inclusion (`fixed_r2_bin_auroc.py`):
  within fixed `r²` bins, how well each score separates STRICT pairs. The
  substantive result is `|D′|` (AUROC ≈ 0.90–0.92) ≫ `r²`/`|C|` (≈ 0.5–0.6); the
  `max(P(B|A),P(A|B))` AUROC of 1.0 is *definitional* (a sanity anchor, not a
  predictor). See `reports/section34_auroc.md`.
* **Rare–common `r²` ceiling** (`stats_empirical.py`): the structural ceiling
  `r² ≤ p_A q_B / (q_A p_B)` (equivalently `r² ≤ MAF_rarer / MAF_other`). Note
  this is a **ceiling, not an inverse correlation** — Spearman(`r²`,`|C|`) is
  positive; what descends with `r²` is the upper *envelope* of `|C|`. See
  `reports/fig1_section3.3_caption.md`.

## Scripts and mapping to the proposed structure

The proposed layout names some analyses as separate files; to avoid splitting
working, well-tested code, several remain consolidated. Mapping:

| Proposed name | Provided by | Reads → Writes |
|---------------|-------------|----------------|
| (fetch) | `fetch_1000g.py` | 1000G FTP → `data/H_all.npz` |
| `compute_pairwise_ld.py` | `compute_pairwise_ld.py` *(was `empirical_pairs.py`)* | `data/H_all.npz` → `data/empirical_pairs.csv` |
| `classify_carrier_sets.py` | `mc_common.py` (`quants`/class logic) + the per-pair table from `compute_pairwise_ld.py` | carrier-set class per pair |
| `fixed_r2_bin_auroc.py` | `fixed_r2_bin_auroc.py` *(was `section34_auroc.py`)* | `data/H_all.npz` → `results/section34_auroc_table.csv` |
| `rare_common_ceiling_check.py` | `stats_empirical.py` (§3.2/3.3/3.5, incl. the ceiling) | `data/empirical_pairs.csv` → `results/stats_empirical_summary.txt` |
| `make_empirical_figures.py` | `make_empirical_figures.py` *(was `figure1_scatter.py`)* | `data/empirical_pairs.csv` → `figures/fig1_empirical_scatter.png/.pdf` |

`mc_common.py` is the shared LD/simplex core (`quants()` plus the simplex helpers
`V, LAB, to3d, g2_step`); it is imported by the empirical scripts here and by the
`animations/` trajectory scripts.

## Reproduction

```bash
python empirical_1000g/fetch_1000g.py            # build data/H_all.npz  (~2.2 GB download)
python empirical_1000g/compute_pairwise_ld.py    # data/empirical_pairs.csv  (large, ~15 GB)
python empirical_1000g/stats_empirical.py        # §3.2/3.3/3.5 stats + ceiling check
python empirical_1000g/make_empirical_figures.py # Figure 1
python empirical_1000g/fixed_r2_bin_auroc.py     # AUROC table (recomputes from H_all.npz)
```

Full empirical runs are **computationally heavy** (multi-GB download and a
~15 GB per-pair table); see `REPRODUCIBILITY.md` for notes.
