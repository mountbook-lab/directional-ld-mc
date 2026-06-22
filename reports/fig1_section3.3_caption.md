# Figure 1 caption + §3.3 — updated to the empirical numbers

All values below are computed by `empirical_pairs.py` on the pooled 1000G Phase 3
panel (no EM, direct haplotype counting). Source of every number: the SUMMARY
block of `empirical_pairs.py` and its STEP 5b `|C|` envelope table.

Key parameters: MHC chr6:29,700,000–33,100,000 + NEGR1 chr1:71,500,000–73,000,000
(GRCh37); biallelic SNPs at MAF ≥ 0.01; within-region pairs ≤ 100 kb apart;
pooled 2,504 individuals = 5,008 haplotypes (AFR 1,322 / AMR 694 / EAS 1,008 /
EUR 1,006 / SAS 978). TOTAL pairs = **156,604,320** (MHC 154,804,848; NEGR1
1,799,472). [caption previously said 27,462.]

---

## Figure 1 caption (replacement)

**Figure 1. Empirical behavior of LD measures across 156,604,320 SNP pairs
(1000 Genomes Phase 3).** All within-region pairs of biallelic SNPs at
minor-allele frequency ≥ 0.01 separated by ≤ 100 kb, in the MHC
(chr6:29.7–33.1 Mb) and NEGR1 (chr1:71.5–73.0 Mb) regions (GRCh37), computed by
direct haplotype counting on the pooled panel (2,504 individuals = 5,008
haplotypes, all five super-populations). **(A)** D′ vs r²; **(B)** D′ vs |C|;
**(C)** r² vs |C|. Points are colored by the minor-allele frequency of the rarer
SNP (viridis); the r² < 0.2 (rare–common) band is shaded in A and C. For
legibility a random subsample of 60,000 pairs is plotted; all statistics are
computed on the full set. At D′ = 1 (n = 21,652,485 pairs; top edge of A and B),
r² spans essentially the full interval (median 0.004, IQR 0.001–0.014, range
0.0001–1.0; 95.7 % of these pairs have r² < 0.2) while |C| stays informative
(median 0.078), so high-D′ rare–common pairs occupy the low-r²/high-|C| region.
Panel C shows the structural ceiling: the upper envelope of |C| descends with r²
(99th-percentile |C| per r² bin falls from 0.72 at r² ∈ [0.1,0.2) to 0.08 at
r² ∈ [0.9,1.0)).

---

## §3.3 (replacement)

> **Heads-up / change of claim.** The previous draft stated an *inverse*
> r²–|C| relationship and expected a strongly negative correlation. The data do
> **not** support that: the correlation is positive. The real, defensible
> structure is a *descending upper envelope / ceiling*, written below.

**§3.3 r² and |C| are not inversely correlated; |C| is bounded by a structural
ceiling that tightens as r² increases.**

Across all 156,604,320 pairs the rank correlation between r² and |C| is
**positive**, not negative (Spearman ρ = **+0.39** overall; **+0.66** among
D′ = 1 pairs; **+0.42** among D′ ≥ 0.9 pairs), because both measures vanish near
linkage equilibrium and grow together away from it. The directional structure is
therefore not a negative correlation but an **upper bound**: at a given r² the
attainable |C| is capped, and the cap tightens as r² rises. Empirically the 99th
percentile of |C| within r² bins falls monotonically from 0.72 at r² ∈ [0.1,0.2)
to 0.44 at [0.5,0.6) and 0.08 at [0.9,1.0), and the median |C| from 0.13 to 0.004
over the same range. This descending envelope is the algebraic ceiling of §3.5
(r² ≤ MAF_rarer/MAF_other), which holds for 99.99 % of pairs (23,874 of
156,604,320 numerical exceptions; maximum excess 3.7 × 10⁻⁶). The ceiling is not
absolute in |C|: rare–rare pairs — both minor-allele frequencies small but
unequal, e.g. 0.02 and 0.05 — can attain both high r² and high |C|, so the
maximum |C| per r² bin stays ≈ 0.9 across the entire r² range even as the bulk of
the distribution collapses toward zero. Consequently r² and |C| capture
complementary information: r² conflates allele-frequency divergence with linkage,
whereas |C| isolates the directional/structural component, and the two coincide
only when the two alleles are matched in frequency.

---

## Supporting table (§3.3 / Panel C envelope) — STEP 5b output

| r² bin | n | max \|C\| | p99 \|C\| | median \|C\| |
|---|---:|---:|---:|---:|
| [0.0,0.1) | 128,946,109 | 0.892 | 0.604 | 0.085 |
| [0.1,0.2) | 13,986,484 | 0.938 | 0.718 | 0.132 |
| [0.2,0.3) | 5,412,289 | 0.947 | 0.696 | 0.118 |
| [0.3,0.4) | 2,760,136 | 0.951 | 0.627 | 0.084 |
| [0.4,0.5) | 1,518,497 | 0.962 | 0.597 | 0.073 |
| [0.5,0.6) | 1,112,568 | 0.969 | 0.437 | 0.068 |
| [0.6,0.7) | 745,708 | 0.971 | 0.341 | 0.057 |
| [0.7,0.8) | 587,322 | 0.965 | 0.256 | 0.040 |
| [0.8,0.9) | 528,232 | 0.970 | 0.162 | 0.027 |
| [0.9,1.0) | 1,006,975 | 0.972 | 0.075 | 0.004 |
