# Reproducibility

## Python version

Python ≥ 3.10 (developed and verified on CPython 3.12).

## Required packages

Install with either:

```bash
pip install -r requirements.txt
# or
conda env create -f environment.yml && conda activate directional-ld-mc
```

Core packages: `numpy`, `scipy`, `pandas`, `scikit-learn`, `matplotlib`,
`sympy` (Fisher-geometry symbolic algebra), and `Pillow` (animation GIFs).
System tools for the empirical fetch step only: `htslib` (`tabix`, `bgzip`),
`bcftools`, `wget`.

## Working directory

Run **all** scripts from the repository root. Paths to `data/`, `outputs/`,
`figures/`, `results/`, and the shared modules
(`empirical_1000g/mc_common.py`, `dynamic_topology/wf_engine.py`,
`fisher_geometry/md_leaf.py`) are resolved relative to the root.

## Expected input data

* Fisher geometry and Wright–Fisher simulations need **no input data**.
* Empirical analyses need the public 1000 Genomes Phase 3 bundle
  `data/H_all.npz`, built by `empirical_1000g/fetch_1000g.py`
  (≈ 2.2 GB download). Raw 1000 Genomes data are **not** redistributed.
  Region definitions: `empirical_1000g/config/regions_grch37.tsv`.

## Commands

### Fisher geometry checks (fast; no data)

```bash
python fisher_geometry/01_parametrize_md_leaf.py        # haplotype freqs, Σ=1
python fisher_geometry/02_metric_components_sympy.py     # g_MM=2, g_MD=0, g_DD=16; orthogonality
python fisher_geometry/03_brioschi_curvature.py          # axis K(s), K=1/4 on s=1/2, positivity
python fisher_geometry/04_embedding_curvature.py         # √-embedding cross-check vs Brioschi
python fisher_geometry/05_feasible_domain.py             # outputs/fisher_geometry/feasible_domain.png
python fisher_geometry/06_plot_md_leaf.py                # leaf frequency contours
python fisher_geometry/07_plot_curvature_surfaces.py     # axis K(s) + s=1/2 surface
python fisher_geometry/08_plot_mc_representation.py       # (M,C) image of the leaf
# appendix checks (assert-based; usable as tests):
python fisher_geometry/appendix_checks/check_metric_symmetry.py
python fisher_geometry/appendix_checks/check_orthogonality_axes.py
python fisher_geometry/appendix_checks/check_curvature_axis.py
python fisher_geometry/appendix_checks/check_s_half_constant_curvature.py
```

### Dynamic topology simulations (no data)

```bash
python dynamic_topology/mode1_formation.py       # formation / persistence
python dynamic_topology/mode2_visibility.py      # visibility change
python dynamic_topology/mode3_breaking.py        # breakdown
python dynamic_topology/specificity_erosion.py   # specificity erosion within STRICT
python dynamic_topology/fig2_three_modes.py      # Figure 2
python dynamic_topology/parameter_sweeps/sweep_recombination.py
python dynamic_topology/parameter_sweeps/sweep_mutation.py
python dynamic_topology/parameter_sweeps/sweep_selection.py
python dynamic_topology/parameter_sweeps/bottleneck_control.py
```

### Empirical 1000G analyses (heavy)

```bash
python empirical_1000g/fetch_1000g.py            # build data/H_all.npz (~2.2 GB download)
python empirical_1000g/compute_pairwise_ld.py    # data/empirical_pairs.csv (~15 GB table)
python empirical_1000g/stats_empirical.py        # §3.2/3.3/3.5 + rare–common r² ceiling
python empirical_1000g/make_empirical_figures.py # Figure 1
python empirical_1000g/fixed_r2_bin_auroc.py     # fixed-r²-bin AUROC table
```

> **Note — full empirical runs are computationally heavy.** `fetch_1000g.py`
> downloads ≈ 2.2 GB; `compute_pairwise_ld.py` builds a ≈ 15 GB per-pair table
> over ~1.57×10⁸ pairs and `stats_empirical.py` streams it in chunks. Budget
> disk space and time accordingly. The theory and simulation results above
> reproduce in seconds–minutes with no downloads.

### Animations (optional; needs Pillow)

```bash
python animations/sim_time/sim_time.py           # self-contained
python animations/sim_mc/sim_mc.py               # self-contained (uses mc_common)
python animations/region_real/region_real.py     # needs data/H_all.npz
python animations/real_mc/real_mc.py             # needs data/H_all.npz (uses mc_common)
python animations/concept/curl_overestimate.py   # concept schematic
# then open animations/viewer/index.html in a browser
```

## Output directory conventions

* `outputs/fisher_geometry/`, `outputs/dynamic_topology/`, `outputs/animations/`
  for new scripts; legacy empirical/figure scripts write to repo-root `figures/`
  and `results/`. All of these are git-ignored and regenerable
  (see `outputs/README.md`).

## Verification quick check

The Fisher-geometry verification scripts and `appendix_checks/` `assert` their
targets, so a fast end-to-end sanity run is:

```bash
for s in 01_parametrize_md_leaf 02_metric_components_sympy \
         03_brioschi_curvature 04_embedding_curvature; do
  python fisher_geometry/$s.py >/dev/null && echo "OK $s" || echo "FAIL $s"
done
```
