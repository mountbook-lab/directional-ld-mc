# dynamic_topology/

Two-locus Wright–Fisher simulations for the dynamic-topology manuscript
(*“Formation, persistence, and breakdown of carrier-set topology in linkage
disequilibrium…”*). Pure simulation — no input data required.

Run **from the repository root**, e.g. `python dynamic_topology/mode1_formation.py`.
Mode/figure scripts save panels to `figures/` (repo root) and print their §4
tables to stdout; the new specificity-erosion and sweep scripts write to
`outputs/dynamic_topology/`.

## Shared engine

`wf_engine.py` is the shared two-locus, four-haplotype Wright–Fisher engine.
State vector `x = [x_AB, x_Ab, x_aB, x_ab]` (sums to 1). One generation updates in
the order

```
selection → recombination → mutation → admixture → multinomial drift
```

(any component is skipped when its parameter is 0). Defaults:

* `2N = 4000` haplotypes (`N = 2000` diploid);
* `T = 720` generations;
* absence threshold `eps = 1/(2N)`.

It also provides `observables()` (pA, pB, D, signed-r, r², |D′|, P(B|A), P(A|B),
M, C, segregating/strict flags) and `carrier_class()`.

## Carrier-set classes

`carrier_class()` returns one of:

* `DISJOINT`
* `PARTIAL`
* `STRICT_A_in_B` (STRICT A ⊆ B)
* `STRICT_B_in_A` (STRICT B ⊆ A)
* `IDENTICAL`

A-carriers = `{AB, Ab}`, B-carriers = `{AB, aB}`; inclusion holds when the
“one-without-the-other” haplotype is absent (frequency `< eps`).

## The three modes + specificity erosion

| Script | Mode | What it shows |
|--------|------|---------------|
| `mode1_formation.py` | **Formation / persistence** | a rare focal allele A born nested on a common B background stays STRICT under low recombination and peels off (STRICT→PARTIAL) under high recombination |
| `mode2_visibility.py` | **Visibility change** | on the STRICT face, selection/drift move `r²` (and signed-r) while `|D′|` and `P(B|A)` are invariant — visibility changes, topology does not |
| `mode3_breaking.py` | **Breakdown** | a recombination/gene-conversion pulse introduces the previously absent forbidden haplotype `Ab`, dropping `|D′|<1` and shifting STRICT→PARTIAL |
| `specificity_erosion.py` | **Specificity erosion** | STRICT inclusion is preserved (`x_Ab≈0`, `|D′|=1`, `P(B|A)=1`) but partner-allele expansion grows B, so tag specificity `P(A|B)` falls. The default example reproduces the manuscript-scale erosion `P(A|B) ≈ 0.73 → ≈ 0.10` over `T=720` while `|D′|` and `P(B|A)` stay `≈ 1` |
| `fig2_three_modes.py` | **Figure 2** | the three modes as motions relative to the `|D′|=1` boundary: simplex + (r², |D′|) measure plane + time series |

## Parameter sweeps

Lightweight wrappers around `wf_engine` (in `parameter_sweeps/`):

| Script | Sweeps | Reports |
|--------|--------|---------|
| `sweep_recombination.py` | recombination rate `r` | final STRICT fraction, mean `|D′|`, mean `r²` |
| `sweep_mutation.py` | mutation/regeneration rate `mu` | final carrier-class mix |
| `sweep_selection.py` | selection `s_AB` on the STRICT face | `r²` moves while `|D′|` held high (Mode-2 knob) |
| `bottleneck_control.py` | population size `2N` | pure-drift segregating fraction and STRICT persistence |

## Reproduction

```bash
python dynamic_topology/mode1_formation.py      # formation / persistence table + panel
python dynamic_topology/mode2_visibility.py     # visibility table + panel
python dynamic_topology/mode3_breaking.py       # breakdown table + panel
python dynamic_topology/specificity_erosion.py  # specificity-erosion table + panel
python dynamic_topology/fig2_three_modes.py     # Figure 2
python dynamic_topology/parameter_sweeps/sweep_recombination.py   # (and the other sweeps)
```
