## Code Availability

All code used for the geometric, empirical, and simulation analyses is organized in the directional-ld-mc repository [TO COMPLETE: GitHub URL; Zenodo DOI if available].

The `fisher_geometry/` directory contains symbolic and numerical verification scripts for the Fisher-geometric results reported in the present note, including the parametrization of the `(M,D)` leaf, computation of the induced Fisher metric, verification of orthogonality along `M=0` and `D=0`, Gaussian-curvature evaluation by the Brioschi-formula route, curvature evaluation through the square-root embedding route, and generation of the feasible-domain and curvature figures.

The `dynamic_topology/` directory contains the two-locus Wright–Fisher simulation engine and scripts for the three dynamic modes analyzed in the companion paper: formation and persistence, visibility change, and breakdown. It also contains the specificity-erosion simulation and scripts used to generate the three-mode schematic and time-series figures.

The `empirical_1000g/` directory contains scripts for computing two-locus haplotype frequencies from phased 1000 Genomes Phase 3 data, classifying carrier-set topology, evaluating fixed-`r²`-bin AUROC for STRICT inclusion, and checking the rare–common `r²` ceiling. Raw 1000 Genomes data are not redistributed; instructions for obtaining the public input data and reproducing the analysis are provided in the repository README.

Supplementary animations and the browser-based viewer are provided in the `animations/` directory.
