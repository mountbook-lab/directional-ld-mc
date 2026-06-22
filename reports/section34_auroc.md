# §3.4 — AUROC for nested carrier-set detection (5 scores)

Computed by `section34_auroc.py` from `data/H_all.npz` (pooled 1000G Phase 3,
5,008 haplotypes; direct haplotype counting). Nested label:
`|S_A \ S_B| / |S_A| <= 0.05` in either direction. r2 bins are center ± 0.05.
Full machine-readable table: `results/section34_auroc_table.csv`.

## MHC

| r² bin | n | n_nested | r² | \|D′\| | \|Δ\| | max(P(B\|A),P(A\|B)) | \|C\| |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 8,247,846 | 2,344,973 | 0.540 | 0.897 | 0.870 | 1.000\* | 0.598 |
| 0.50 | 1,261,156 |   702,366 | 0.546 | 0.906 | 0.707 | 1.000\* | 0.520 |
| 0.80 |   546,734 |   476,252 | 0.619 | 0.924 | 0.737 | 1.000\* | 0.585 |

## pooled (MHC + NEGR1)

| r² bin | n | n_nested | r² | \|D′\| | \|Δ\| | max(P(B\|A),P(A\|B)) | \|C\| |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 8,296,823 | 2,360,012 | 0.540 | 0.897 | 0.870 | 1.000\* | 0.597 |
| 0.50 | 1,276,307 |   708,659 | 0.545 | 0.905 | 0.708 | 1.000\* | 0.520 |
| 0.80 |   556,824 |   482,641 | 0.615 | 0.914 | 0.738 | 1.000\* | 0.575 |

\* **Definitional, not predictive.** The nested label
`|S_A \ S_B|/|S_A| <= 0.05` is exactly `max(P(B|A), P(A|B)) >= 0.95`, so this
score separates the classes by construction (AUROC = 1.0). Report it only as a
sanity anchor; the substantive comparison is among r², |D′|, |Δ|, |C|.

## §3.4 text (replacement)

**§3.4 |D′| detects nested carrier sets; r² and |C| do not.** Within fixed r²
bins, |D′| separates nested from non-nested pairs far better than r² (AUROC
0.90–0.92 vs 0.54–0.62 at r² ≈ 0.20 / 0.50 / 0.80; MHC and pooled essentially
identical, MHC being 98.8 % of pairs). |Δ| is intermediate (0.71–0.87, strongest
at low r²), and |C| is weak (0.52–0.60), comparable to r² itself. The conditional
score max(P(B|A), P(A|B)) attains AUROC = 1.0, but only because the nested label
is the threshold max(P(B|A), P(A|B)) ≥ 0.95; it is therefore a definitional anchor
rather than an independent predictor. The substantive result is that linkage
strength as captured by r² (or |C|) carries almost no information about whether
one allele's carrier set is contained in the other's, whereas |D′| does.
