# outputs/

Generated artifacts (figures, tables, animations). **Git-ignored** except this
README and any explicitly committed small example/placeholder files.

## Conventions

* New scripts write under a per-component subdirectory:
  * `outputs/fisher_geometry/` — feasible-domain, leaf, curvature, and `(M,C)` figures;
  * `outputs/dynamic_topology/` — specificity-erosion and (optional) sweep figures;
  * `outputs/animations/` — rendered GIF/PNG animations.
* Legacy empirical/figure scripts still write to the repository-root `figures/`
  and `results/` directories (also git-ignored); these are documented in
  `empirical_1000g/README.md`.
* Everything here is regenerable from the scripts; nothing in `outputs/` is an
  input. Do not commit large generated files.

See `REPRODUCIBILITY.md` for the commands that populate these directories.
