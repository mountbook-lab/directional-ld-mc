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
| `appendix_checks/check_metric_symmetry.py` | `g_MD = g_DM` |
| `appendix_checks/check_orthogonality_axes.py` | `g_MD = 0` on `M=0` and `D=0` |
| `appendix_checks/check_curvature_axis.py` | Brioschi `K(s,0,0)` `=` closed form |
| `appendix_checks/check_s_half_constant_curvature.py` | `K = 1/4` on the `s=1/2` leaf |

The numbered verification scripts (`01`–`04`) and all `appendix_checks/` scripts
`assert` their targets and exit non-zero on failure, so they double as a test
suite.

## Notes

* The full symbolic Gaussian curvature is large; `md_leaf.brioschi_numeric()`
  lambdifies the metric components and their partials and assembles the Brioschi
  determinants numerically. This is fast and is what the verification scripts use.
* The square-root embedding gives an independent curvature route (Gauss equation
  for a 2-surface in `R⁴`); `04` confirms it agrees with Brioschi to machine
  precision.
