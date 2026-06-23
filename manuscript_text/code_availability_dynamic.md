## Code Availability

Simulation and analysis code are available in the directional-ld-mc repository [TO COMPLETE: GitHub URL; Zenodo DOI if available]. The `dynamic_topology/` directory contains the shared two-locus Wright–Fisher engine (`wf_engine.py`) and scripts for the three dynamic modes analyzed in this paper: `mode1_formation.py`, `mode2_visibility.py`, `mode3_breaking.py`, and `specificity_erosion.py`. The script `fig2_three_modes.py` reproduces the three-mode figure and associated time-series summaries.

The `empirical_1000g/` directory contains scripts for direct haplotype counting from phased 1000 Genomes Phase 3 data, carrier-set classification, fixed-`r²`-bin AUROC analysis, and rare–common `r²`-ceiling checks. Raw 1000 Genomes data are publicly available and are not redistributed in the repository.

The `fisher_geometry/` directory contains the symbolic and numerical verification code for the Fisher-geometric companion note, including metric computation, curvature verification, feasible-domain plotting, and square-root-embedding checks. Supplementary animations and a browser viewer are provided in the `animations/` directory.
