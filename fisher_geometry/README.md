# fisher_geometry/

Symbolic and numerical verification for the Fisher-geometry manuscript
(*“Why linkage disequilibrium measures disagree: Fisher geometry of rare–common
haplotype structure”*). Everything here reproduces the theoretical and numerical
checks reported in that note.

Run all scripts **from the repository root**, e.g.
`python fisher_geometry/03_brioschi_curvature.py`.
Shared algebra lives in `md_leaf.py` (imported by every script and check, so the
parametrization, metric, and curvature routines agree exactly — no duplication).
Figures are written to `outputs/fisher_geometry/`.

## What it reproduces

* **Parametrization of the fixed-frequency `(M,D)` leaf**, with haplotype
  frequencies

  * `x11 = s² − M²/4 + D`
  * `x10 = s(1−s) + M/2 + M²/4 − D`
  * `x01 = s(1−s) − M/2 + M²/4 − D`
  * `x00 = (1−s)² − M²/4 + D`

  (which sum to 1 identically).

* **Feasible-domain checks** from haplotype non-negativity (`x_h ≥ 0`).

* **Induced Fisher metric**

  * `g_ij = Σ_h (∂_i x_h)(∂_j x_h)/x_h`,  with components `g_MM`, `g_MD`, `g_DD`.

* **Verification of:**

  * local anisotropy at `(s,M,D)=(1/2,0,0)`: `g_MM = 2`, `g_MD = 0`, `g_DD = 16`;
  * exact orthogonality `g_MD = 0` along `M=0` and along `D=0`;
  * Gaussian curvature by **both** the Brioschi route and the
    square-root-embedding route (independent cross-check);
  * the closed-form curvature on the symmetry axis
    `K(s) = 1/4 + (2s−1)²/[4 s (1−s)]`;
  * constant curvature `K = 1/4` on the `s = 1/2` leaf;
  * boundary / rare-variant behavior of the metric determinant via the feasible
    domain.

## Scripts

| Script | Reproduces |
|--------|-----------|
| `md_leaf.py` | shared core: parametrization, Fisher metric, Brioschi curvature (symbolic + numeric), feasible-domain predicate |
| `01_parametrize_md_leaf.py` | the four haplotype frequencies; checks `Σ_h x_h = 1` |
| `02_metric_components_sympy.py` | `g_MM, g_MD, g_DD`; anisotropy `(2,0,16)`; orthogonality on the axes |
| `03_brioschi_curvature.py` | Brioschi `K`: axis closed form, constant `K=1/4` on `s=1/2`, interior positivity |
| `04_embedding_curvature.py` | `φ_h = 2√x_h` embedding; first fundamental form `=` Fisher metric; embedding `K` cross-checks Brioschi |
| `05_feasible_domain.py` | feasible `(M,D)` region per `s` → `outputs/fisher_geometry/feasible_domain.png` |
| `06_plot_md_leaf.py` | haplotype-frequency contours on the leaf |
| `07_plot_curvature_surfaces.py` | axis `K(s)` and the flat `s=1/2` curvature surface |
| `08_plot_mc_representation.py` | image of the leaf in the `(M,C)` representation |
| `fig1_feasible_domains.py` | **manuscript Figure 1** — feasible `(M,D)` domains, `s∈{0.2,0.3,0.4,0.5}` |
| `fig2_geometric_portrait.py` | **manuscript Figure 2** — `s=0.3` leaf, √-embedding, `K`-shaded portrait |
| `fig3_metric_cross_term.py` | **manuscript Figure 3** — normalized cross-term `ρ = g_MD/√(g_MM g_DD)` |
| `fig4_curvature_surfaces.py` | **manuscript Figure 4** — Gaussian curvature `K(M,D;s)` heatmaps, `s∈{0.3,0.4,0.5}` |
| `fig5_embedded_leaves.py` | **manuscript Figure 5** — `√x` embedded leaves colored by `K`, `s∈{0.2,0.35,0.5}` |
| `fig6_wf_drift.py` | **manuscript Figure 6** — Wright–Fisher drift cloud + anisotropy `√(g_DD/g_MM)` |
| `appendix_checks/check_metric_symmetry.py` | `g_MD = g_DM` |
| `appendix_checks/check_orthogonality_axes.py` | `g_MD = 0` on `M=0` and `D=0` |
| `appendix_checks/check_curvature_axis.py` | Brioschi `K(s,0,0)` `=` closed form |
| `appendix_checks/check_s_half_constant_curvature.py` | `K = 1/4` on the `s=1/2` leaf |

The numbered verification scripts (`01`–`04`) and all `appendix_checks/` scripts
`assert` their targets and exit non-zero on failure, so they double as a test
suite.

## Manuscript figures (`fig1`–`fig3`)

Publication reproductions of manuscript Figures 1–3. All three reuse the shared
`md_leaf.py` core, write a **600-dpi PNG and a vector PDF** to
`outputs/fisher_geometry/`, print an `EXPECTED / OBSERVED / PASS·FAIL` block, and
accept `--strict` (exit 1 on any failed check) and `--dpi N`.

```bash
python fisher_geometry/fig1_feasible_domains.py     # Figure 1
python fisher_geometry/fig2_geometric_portrait.py   # Figure 2
python fisher_geometry/fig3_metric_cross_term.py    # Figure 3
#   … add --strict for a hard exit on any failed assertion
```

| Figure | Output (PNG + PDF) | Inputs / parameters | Numerical checks |
|--------|--------------------|---------------------|------------------|
| **1** `fig1_feasible_domains.py` | `fig1_feasible_domains.{png,pdf}` | `S_VALUES={0.2,0.3,0.4,0.5}`; `NGRID=400`; axis extent `|M|≤2·min(s,1−s)`; the four exact boundary curves (`x11,x00,x10,x01 = 0`); `M=0`/`D=0` reference lines; `D_max=s(1−s)`, `D_min=−s²` markers | every point of the shaded region has all four haplotype freqs `≥ −1e-9` (`md_leaf.numeric_freqs`); `D_max`/`D_min` equal the closed forms |
| **2** `fig2_geometric_portrait.py` | `fig2_geometric_portrait.{png,pdf}` | `s=0.3`; `NGRID=130`; **boundary exclusion** `SURF_EPS=0.010` (min haplotype freq); square-root embedding `φ_h=2√x_h` → fixed **Helmert** 3-D projection orthogonal to `(1,1,1,1)`; `K` range `[0.30,0.70]`; view `elev=30, azim=−60` | central-point curvature `K(s,0,0)` equals `closed_form_axis_curvature(s)` for `s∈{0.2,0.3,0.4,0.5}` (e.g. `K(0.3,0,0)=0.4405`); `K>0` across the retained surface |
| **3** `fig3_metric_cross_term.py` | `fig3_metric_cross_term.{png,pdf}` | `S_VALUES={0.2,0.3,0.4,0.5}`; `NGRID=500`; **boundary exclusion** `BOUNDARY_EPS=0.010`; **common** diverging color scale (`RdBu_r`, `±max|ρ|`); black `ρ=0` contour | `|ρ| ≈ 0` on the exact zero lines `M=0` and `D=0` (`≤1e-8`; observed `≤5e-11`) |
| **4** `fig4_curvature_surfaces.py` | `fig4_curvature_surfaces.{png,pdf}` | `S_VALUES={0.3,0.4,0.5}`; `NGRID=320`; **boundary exclusion** `BOUNDARY_EPS=0.008`; `YlOrRd`, per-panel colorbar; thick black feasible boundary | `K(s,0,0)` = closed form; `s=0.5` leaf has **constant** `K=1/4`; `K>0` on every panel |
| **5** `fig5_embedded_leaves.py` | `fig5_embedded_leaves.{png,pdf}` | `S_VALUES={0.2,0.35,0.5}`; `NGRID=150`; `SURF_EPS=0.010`; same `√x` Helmert 3-D embedding as Fig 2; **common** `magma` `K` scale; view `elev=20, azim=−62` | `K(s,0,0)` = closed form (`0.8125/0.3489/0.25`); `s=0.5` leaf constant `K=1/4` |
| **6** `fig6_wf_drift.py` | `fig6_wf_drift.{png,pdf}` | `2N=1000`, `SEED=0`; **statistics/asserts on the full `N_REPL=40,000` replicates**; **plot = fixed `N_PLOT=3,000`-point subsample** (panel A only); panels **(A)/(B)** per the caption | measured `σ_M/σ_D ≈ √8`; `Var(M)`, `Var(D)` match `(1/2N)g⁻¹` (ratio ≈ 1.00); central-curve `√(g_DD/g_MM)` at `s=½` **=** `√8` exactly |

**Figure 6 — statistics vs plotted subsample.** All reported numbers and every
assertion (the `σ_M/σ_D` ratio and the covariance-vs-`(1/2N)g⁻¹` check) use the
**full 40,000 one-generation replicates** (matching the manuscript body and
Section 8). Only the drift cloud drawn in panel (A) is thinned to a **fixed
3,000-point subsample** (`SEED=0`) for legibility; this subsample never enters a
statistic. The distinction is stated in the script docstring, in an on-figure
note in panel (A), and here. Panels are labelled **(A)/(B)** to match the figure
caption (an earlier draft image mislabelled them A/C).

**Minor-allele / display conventions.** Figure 2 uses the *same* square-root
Fisher embedding and Helmert 3-D projection as the empirical Fisher-3-sphere
figure: `y_h = 2√x_h` (radius-2 sphere in ℝ⁴), orthogonally projected onto the
3-D subspace orthogonal to the symmetric axis `(1,1,1,1)`. This is a
**visualization of the induced Fisher geometry, not a Euclidean embedding with
preserved distances** — only the intrinsic Gaussian curvature (computed via the
Brioschi route, projection-independent) is metric. Figure 3's `BOUNDARY_EPS=0.010`
is what makes the reported per-panel `max|ρ|` (`0.789/0.818/0.858/0.959` for
`s=0.2/0.3/0.4/0.5`) finite and stable: `ρ → ±1` as any haplotype frequency → 0.

## Notes

* The full symbolic Gaussian curvature is large; `md_leaf.brioschi_numeric()`
  lambdifies the metric components and their partials and assembles the Brioschi
  determinants numerically. This is fast and is what the verification scripts use.
* The square-root embedding gives an independent curvature route (Gauss equation
  for a 2-surface in `R⁴`); `04` confirms it agrees with Brioschi to machine
  precision.
