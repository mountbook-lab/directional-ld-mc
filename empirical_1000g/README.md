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
| `fig7_eas_mhc.py` | `fig7_eas_mhc.py` | `data/H_all.npz` + `config/regions_grch37.tsv` → `figures/fig7_eas_mhc.png/.pdf`, `results/fig7_eas_mhc_summary.txt`, `results/fig7_eas_mhc_boundary_envelope.csv` |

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
python empirical_1000g/fig7_eas_mhc.py           # Figure 7 (EAS MHC subset) + summary/envelope
```

Full empirical runs are **computationally heavy** (multi-GB download and a
~15 GB per-pair table); see `REPRODUCIBILITY.md` for notes.

## Figure 7 — EAS MHC subset (`fig7_eas_mhc.py`)

Formal reproduction of the EAS super-population MHC illustration of the
rare–common blind spot. Reads only `data/H_all.npz` (no 15 GB per-pair table
needed) and runs in ~1 minute.

```bash
python empirical_1000g/fig7_eas_mhc.py            # soft verification, runs to completion
python empirical_1000g/fig7_eas_mhc.py --strict   # exit(1) if any verification check fails
```

**Inputs**

* `data/H_all.npz` — phased haplotype matrix (built by `fetch_1000g.py`).
* `config/regions_grch37.tsv` — MHC region bounds. If the `MHC` row is missing
  the script exits with a fatal error (as it does for a missing bundle, missing
  npz keys, or a haplotype/label column-count mismatch).

**Outputs** (all git-ignored)

* `figures/fig7_eas_mhc.png` / `.pdf` — Figure 7. **(A)** EAS MHC pairs on the
  Fisher 3-sphere (square-root embedding) colored by `|D′|`; **(B)** among
  boundary pairs, `|C|` vs `r²` colored by mean frequency `s`.
* `figures/fig7_eas_mhc_r2_dprime_diagnostic.png` — auxiliary `r²`-vs-`|D′|`
  diagnostic. This is a *diagnostic only*; the Fisher-3-sphere panel A is the
  actual Figure 7, not this scatter.
* `results/fig7_eas_mhc_summary.txt` — the verification block (EXPECTED /
  OBSERVED / PASS·FAIL) and all reported numbers.
* `results/fig7_eas_mhc_boundary_envelope.csv` — the summary table underlying
  panel B: per-`r²`-bin `n`, `max|C|`, `p99|C|`, `median|C|` over boundary pairs.

**Fixed analysis definition**

* super-population **EAS** (1,008 haplotypes); region **MHC**
  chr6:29,700,000–33,100,000 (GRCh37, read from config);
* biallelic SNPs with **EAS** minor-allele frequency ≥ 0.01;
* within-region pairs at inter-SNP distance ≤ 100 kb;
* LD quantities from the single `mc_common.quants()` engine.

**Minor-allele coding (fold).** After the EAS MAF filter, each locus is *folded*
so that the tracked allele "1" is the allele that is **minor within EAS**: a SNP
whose EAS ALT frequency `p > 0.5` is replaced by its complement (`H → 1−H`,
`p → 1−p`), giving `p ∈ (0, 0.5]` at every locus. `r²` and `|D′|` are invariant
to this choice, but the *signed* quantities are not: `|C|` is reported under
minor-allele coding (this is what makes the boundary `|C|` ceiling ≈ 0.80; ALT
coding would give a different, larger value). Example-pair verification is
therefore exchange-invariant — pairs are matched by their unordered position
set, and `r²`, `|D′|`, `|C|` are all invariant to swapping the two loci.

**Boundary definition.** A pair is a *boundary pair* when `|D′| ≥ 0.999`
(`DP_BOUNDARY`). With direct haplotype counting there are no pairs in the open
interval `[0.999, 1)`, so this coincides with exact `|D′| == 1`; the script
reports **both** the strict `|D′| == 1` count and the threshold `|D′| ≥ 0.999`
count separately.

**Square-root embedding → 3-D display projection.** Haplotype fractions
`x = (x_AB, x_Ab, x_aB, x_ab)` are mapped by `y_h = 2√x_h`, so `Σ_h y_h² = 4`
and every pair lies on the radius-2 sphere in ℝ⁴ (the Fisher 3-sphere). For
display, `y` is orthogonally projected onto the 3-D subspace **orthogonal to the
symmetric axis `(1,1,1,1)`**, using a fixed orthonormal (Helmert) basis
`u₁ ∝ (1,−1,0,0)`, `u₂ ∝ (1,1,−2,0)`, `u₃ ∝ (1,1,1,−3)`. Removing the symmetric
direction places the centroid `x = (¼,¼,¼,¼)` at the origin and puts boundary
pairs (one haplotype absent) on the outer shell. The projection is fixed and
deterministic.

**Subsampling.** All reported statistics — counts, ranges, the envelope table,
and every verification value — are computed on the **full** eligible pair set.
A random subsample (`FIG_SUBSAMPLE = 60,000`, `SEED = 0`) is drawn **only** for
plotting the two scatter panels and never enters any statistic.

**Verification values** (printed as EXPECTED/OBSERVED/PASS·FAIL, with explicit
tolerances; soft by default, hard under `--strict`):

| quantity | expected |
|---|---|
| SNPs (after MAF + fold) | 45,511 |
| eligible pairs (≤ 100 kb) | 129,297,460 |
| boundary strict `|D′| == 1` | 27,860,117 |
| boundary pairs `|D′| ≥ 0.999` | 27,860,117 |
| boundary `r²` range | ≈ 0.000122 … 1.000000 |
| boundary `|C|` range | 0 … 0.801980 |
| example (rare–common) chr6:29,741,199 × 29,747,389 | MAF 0.012/0.093, `r²` 0.117, `|D′|` 1, `|C|` 0.791 |
| example (balanced) chr6:29,700,079 × 29,700,500 | MAF 0.268/0.268, `r²` 1.000, `|D′|` 1, `|C|` 0 |
