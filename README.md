# directional-ld-mc

This repository contains code and visualization materials for linked manuscripts on directional linkage disequilibrium, carrier-set topology, and Fisher geometry of two-locus haplotype structure.

The repository is organized into four main components:

1. `fisher_geometry/` — symbolic and numerical code for the Fisher geometry of the fixed-frequency `(M,D)` leaf, including metric components, curvature calculations, feasible-domain plots, and square-root-embedding verification.

2. `dynamic_topology/` — two-locus Wright–Fisher simulations for formation and persistence of STRICT carrier-set topology, visibility change under selection or drift, recombination-driven breakdown, and specificity erosion.

3. `empirical_1000g/` — scripts for phased 1000 Genomes Phase 3 analyses, including direct haplotype counting, carrier-set classification, fixed-`r²`-bin AUROC analyses, and rare–common `r²`-ceiling checks.

4. `animations/` — supplementary animations and a browser-based viewer illustrating movement on the haplotype simplex, `(M,C)` representation, simulation trajectories, and empirical regional examples.

Raw 1000 Genomes data are not redistributed. The repository provides scripts, region definitions, and instructions for reproducing the analyses from public input data.

## Linked manuscripts

This single repository supports two related manuscripts:

1. **Fisher geometry manuscript** —
   *“Why linkage disequilibrium measures disagree: Fisher geometry of rare–common haplotype structure.”*
   Primary code: `fisher_geometry/` (theory/numerics), with empirical illustration in `empirical_1000g/`.

2. **Dynamic topology manuscript** —
   *“Formation, persistence, and breakdown of carrier-set topology in linkage disequilibrium: empirical structure in 1000 Genomes and a two-locus Wright–Fisher model.”*
   Primary code: `dynamic_topology/` (Wright–Fisher) and `empirical_1000g/` (1000G structure).

The goal is one unified repository with code separated by conceptual role. Shared logic is kept single-source: the LD definitions live in `empirical_1000g/mc_common.py` (the `quants()` engine plus simplex helpers), the Wright–Fisher engine is `dynamic_topology/wf_engine.py`, and the Fisher-geometry core is `fisher_geometry/md_leaf.py`.

## Repository layout

```text
directional-ld-mc/
  fisher_geometry/      Fisher geometry of the (M,D) leaf (theory + numerics)
  dynamic_topology/     two-locus Wright–Fisher carrier-set dynamics
  empirical_1000g/      phased 1000G Phase 3 LD / carrier-set analyses
  animations/           supplementary animations + browser viewer
  notebooks/            optional demo notebooks
  manuscript_text/      Code Availability statements (one per manuscript)
  outputs/              generated figures/tables (git-ignored)
  data/                 input data (git-ignored; not redistributed)
  reports/              short manuscript-caption / result notes (tracked)
  REPRODUCIBILITY.md    versions, inputs, and run commands
```

Each major directory has its own `README.md` describing its scripts and the
manuscript results they reproduce.

## Quick start

```bash
pip install -r requirements.txt          # or: conda env create -f environment.yml
# Fisher geometry (no input data, fast):
python fisher_geometry/03_brioschi_curvature.py
# Wright–Fisher dynamics (no input data):
python dynamic_topology/specificity_erosion.py
# Empirical 1000G (requires fetched public data; see empirical_1000g/README.md):
python empirical_1000g/fetch_1000g.py
```

All scripts are intended to be run **from the repository root** (paths to
`data/`, `outputs/`, and shared modules are resolved relative to the root).
See `REPRODUCIBILITY.md` for the full command list and `outputs/README.md`
for output conventions.

## Key results (brief)

- Two-locus LD measures (`r²`, Lewontin's `D′`, and the structural component
  `|C| = |D·(1/p_B − 1/p_A)|`) are computed by **direct haplotype counting**
  (no EM reconstruction).
- `r²` and `|C|` are **not** inversely correlated; they obey a structural
  **ceiling** `r² ≤ MAF_rarer/MAF_other` (the *envelope* of `|C|` descends with
  `r²`, while their Spearman correlation is positive). See
  `empirical_1000g/README.md` and `reports/fig1_section3.3_caption.md`.
- **`|D′|`, not `r²`**, detects STRICT (nested) carrier sets; these sets then
  *form*, *stay visible*, or *break* as distinct evolutionary modes
  (`dynamic_topology/`).
- The Fisher geometry of the `(M,D)` leaf explains *why* the measures disagree:
  an anisotropic metric (`g_MM=2`, `g_DD=16` at the center) with positive,
  closed-form Gaussian curvature (`fisher_geometry/`).

## Regions (GRCh37)

- **MHC**   `chr6:29,700,000–33,100,000`
- **NEGR1** `chr1:71,500,000–73,000,000`

Machine-readable definitions: `empirical_1000g/config/regions_grch37.tsv`.

## Data availability

No raw or controlled-access data are redistributed. All inputs are public
1000 Genomes Phase 3 resources downloaded by `empirical_1000g/fetch_1000g.py`.
Large artifacts (`data/*.vcf.gz`, `data/H_all.npz`, `data/empirical_pairs.csv`,
figures, and `outputs/`) are git-ignored and regenerable.

## License

See `LICENSE`.
