# Rewired-mixture simulation (Reviewer #3, comments 7 and 8)

> **STATUS: TO BE CONTINUED.** Pilot results only, 22 December 2026. Do not quote these numbers in the response letter or the manuscript. See "To do" below.

## Question

Can mixing subpopulations that are each coordinated, but wired differently, lower GMP-Cor enough to look like Dis-Arrest?

## Current conclusion

- Mixing differently wired populations lowers GMP-Cor. At about 5% non-zero counts, a 50:50 mixture loses about 40%.
- Differences in module size do not cause this. The loss is the same when all populations have identical module sizes and strengths.
- The loss depends strongly on sparsity: about 78% at 1.2% non-zero, about 44% at 5% (both at χ = 0.8).
- At 5% non-zero, two wirings do not explain the roughly 8-fold Reg/Dis difference in the data (24.8 vs 3.0). Many wirings, or sparser data, cannot be ruled out. Dis-Arrest samples are mostly 1.9–3.6% non-zero, between the two levels tested.

## Why the existing simulation is not enough

`simulations/subpopulation_mixing_run.py` (run `subpopulation_mixing_50_50_20260714_164733`: pure 19.6 and 16.2, mixture 11.3; uncoordinated mixture 4.3) is not a controlled comparison:
- **Cell number.** Pure populations have 500 cells, the mixture 1,000. The comment 6–8 draft says "matched total n", which is incorrect.
- **Gene means.** The two groups have different gene means, which adds a between-group mode and raises GMP-Cor.
- **Module sizes and strengths.** Each network seed gives a new Pareto draw.
- **Wiring overlap.** Modules are contiguous blocks of genes, so neighbouring genes can share a module in both networks.

## Matched-module design

- One correlation matrix per replicate, so module sizes, strengths and hubs are identical in every subpopulation. Only the gene identities differ.
- Genes are swapped within expression-rank bins of 20 (arm `strat`), so each module keeps its expression profile. Arm `rand` swaps genes at random.
- Arm `seeds` is the old approach (a new Pareto draw per population), kept for comparison.
- Gene means are shared. Pure populations and mixtures all have 1,000 cells and 2,000 genes.

## Results

**Two-way mixture divided by the mean of its two pure populations** (χ = 0.8, median of 6 replicates)

| Non-zero counts | Same modules (`strat`) | Same modules (`rand`) | Different module sizes (`seeds`) |
|---|---|---|---|
| 1.2% | 0.22 | 0.30 | 0.26 |
| 5% | 0.56 | 0.57 | 0.58 |

**Median GMP-Cor, same modules (`strat`)**

| Non-zero | χ | Replicates | Pure | 2 wirings | 4 wirings | 8 wirings |
|---|---|---|---|---|---|---|
| 1.2% | 0.8 | 6 | 21.2 | 5.4 | 1.4 | 0.7 |
| 5% | 0.8 | 6 | 98.5 | 56.2 | 29.1 | 15.5 |
| 5% | 0.5 | 4 | 17.3 | 10.5 | 8.0 | – |
| 5% | 0.4 | 4 | 11.1 | 8.1 | 7.5 | – |
| 5% | 0.3 | 4 | 9.5 | 7.8 | 7.1 | – |

Likely reason for the loss: each module is present in only a fraction of the cells, so its eigenvalue shrinks towards the scrambled threshold.

**First pilot (superseded).** It used different module sizes and 1.2% non-zero counts (4 replicates): pure 24.4, two wirings 5.7, four 1.7, eight 1.0, uncoordinated (χ = 0.1) 0.39. A coordinated minority in an uncoordinated background gave 0.27, 0.59, 0.44 and 2.79 at 5, 10, 20 and 50% of cells. The statement drawn from it, that mixtures reach Dis-Arrest values, was too strong because the counts were too sparse.

## Limitations

- Few replicates, and large variation between networks.
- No run at 5% non-zero matches the Reg-Arrest GMP-Cor (about 25); pure values were 17 or 98.
- At 5% non-zero, weakly correlated populations still score about 7–9 and barely change on mixing. This suggests a background signal unrelated to wiring. Its source is unknown (cell-depth variation is one candidate), and no uncoordinated control was run at this sparsity.
- Non-zero fractions are computed on all 2,000 simulated genes; the values for the real data are computed after undetected genes are removed.

## To do

- [ ] Run uncoordinated cells (χ = 0 and 0.1) at 5% non-zero and find the source of the 7–9 background.
- [ ] Set χ at 2, 3 and 5% non-zero so that the pure population gives about 25.
- [ ] Run 1, 2, 4 and 8 wirings at each sparsity, with more replicates.
- [ ] Run unequal fractions (1–50%) and partial rewiring (10–100% of genes), for the rare and "slightly different" subpopulations the reviewer raised.
- [ ] Turn the pilots into a full runner with a figure and a complete parameter log.
- [ ] Draw the new Fig. S6 panel: GMP-Cor against number of wirings, one line per sparsity, with the uncoordinated reference.
- [ ] Update the answers to comments 6, 7 and 8 and manuscript lines 252–259. Replace the 11.3 / 4.3 table and the "2.7 times above" argument.

## Files

| File | Content |
|---|---|
| `simulations/rewired_mixture_matched_modules_pilot.py` | Matched-module pilot, χ = 0.8 (arms `strat`, `rand`, `seeds`) |
| `simulations/rewired_mixture_chi_pilot.py` | χ = 0.3–0.5 at 5% non-zero |
| `results/simulation_results/logs/rewired_mixture_pilot_20261222.json` | Parameters and per-replicate values for both |
| `results/simulation_results/raw/rewired_mixture_pilot_20261222.txt` | Readable summary |

The first pilot's script was not kept. To rerun from the repo root in the `rnaseq_correlations` environment (each command takes one to four minutes):

```bash
python simulations/rewired_mixture_matched_modules_pilot.py 0.01 3
python simulations/rewired_mixture_matched_modules_pilot.py 0.05 3
python simulations/rewired_mixture_chi_pilot.py
```
