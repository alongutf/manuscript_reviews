# Supplementary Figure S12 — details

**Script:** `scripts/supplementary_figures/figure_s12.py`
**Outputs:** `figure_s12.pdf`, `figure_s12_preview.png` (same directory)
**Addresses:** Reviewer #1, comments 1 and 2.3
**Created:** 2026-08-30

**Updated:** 2026-12-22 (second revision; submitted as Extended Data Fig. S6). Panels B, E and G
are new. Old panel B is now C, old C is now D and old D is now F.
**Second revision:** Reviewer #3, comments 7 and 8 (panel B) and 8 (panel G); Reviewer #5, comment 2.3 (panel E)

Seven panels on a 12 x 7.2 inch canvas. Row 1 shows how mixing two sub-populations affects
GMP-Cor: it rises when they differ in mean expression (A, simulation; C, experiment) and falls
when they differ only in wiring (B, simulation). Row 2 shows how the index scales with the
dimensions of the matrix.

| Panel | Content |
|---|---|
| A | Simulation: different mean expression, same wiring (χ = 0.7), with schematic |
| B | Simulation: same mean expression, different wiring (χ = 0.7), with schematic |
| C | Experimental VapC UMAP with mixing annotation |
| D | Cell subsampling (500-1,000 cells), experiment vs simulation |
| E | Extended cell subsampling (500-8,000 cells), BacDrop, Ma et al. |
| F | Gene subsampling at fixed cell:gene ratio |
| G | Pseudobulk: Reg-Arrest and its single-cell control |

Schematics (A, B): a 14-gene network per population. Edges = co-regulated genes (wiring);
filled / empty nodes = genes on / off (mean expression). In A the edges are the same and the
filled nodes change; in B the filled nodes are the same and the edges change (same graph, genes
reassigned, no shared edge). They are
illustrations: in the simulation the gene means are graded, not on/off.

Colours: population A blue and B orange, as Exponential and VapC-2h in panel C. Experimental data
in D, E and G are black, so they are not read as Reg-Arrest or Dis-Arrest.

## Suggested legend (extends the submitted Extended Data Fig. S6 legend)

> **Extended Data Figure S6: Effect of sub-populations, matrix size and cell pooling on GMP-Cor.**
> **(A-C)** UMAP embedding of mixtures of two sub-populations, with GMP-Cor calculated on each
> population and on the 50:50 mixture with a fixed cell/gene dimension. **(A-B)** Simulated
> populations with high correlations (χ = 0.7 - regulated; 1,000 cells, 2,000 genes; GMP-Cor is the
> mean of 5 simulations). Schematics: edges connect co-regulated genes; filled and empty circles
> represent genes with high and low mean expression. **(A)** Populations with the same gene network
> and different mean expression (inverted expression ranking). The mixture has a higher GMP-Cor than
> either population. **(B)** Populations with the same mean expression and a different gene network:
> module sizes and strengths are identical, but the genes are assigned to different modules. The
> mixture has a lower GMP-Cor than either population, and the populations largely overlap in the
> UMAP. **(C)** Experimental sub-populations analyzed from the UMAP presented in Fig. 5C (blue:
> Exponential; orange: VapC 2h; grey: other time points, not included in the calculation). Note that
> GMP-Cor does not exactly reproduce the calculated per sample GMP-Cor presented in Fig. 5G because
> it is calculated here on the highly variable genes of the union dataset, which do not necessarily
> capture the strongest correlation signal for each dataset separately. **(D)** GMP-Cor as a function
> of number of cells, randomly sub-sampled from the full dataset, for both simulated (blue) and a
> representative regulated dataset (black), relative to its value at 1,000 cells (mean ± SD, 5 draws).
> **(E)** Extended sub-sampling of untreated *K. pneumoniae* (Ma et al.), 500 to 8,000 cells drawn
> from 9,037 cells with a fixed panel of 2,000 genes. Top: GMP-Cor of 10 random draws per cell number
> (grey) and mean ± SD (black). Bottom: coefficient of variation (CV) between draws. The CV falls below
> 10% at 1,000 cells, while GMP-Cor continues to increase with cell number because the noise
> threshold decreases. GMP-Cor should therefore be compared between matrices of matched dimensions.
> **(F)** GMP-Cor as a function of gene number on simulated data (χ = 0.9; cell:gene ratio 1:2;
> mean ± SD, 5 draws) shows a linear relationship, suggesting that GMP-Cor is an extensive quantity.
> Right axis: GMP-Cor normalized by gene number is flat over the presented range. **(G)** GMP-Cor of
> pseudobulk samples as a function of the number of cells per pool, for Reg-Arrest (n = 2 samples).
> Cells were grouped at random and their counts summed (solid line). Pooling reduces the number of
> observations from about 1,000 to about 50; the gene:observation ratio was kept at 2 by using the
> most variable genes. Dashed line: single-cell control, the same number of randomly chosen single
> cells on the same genes. GMP-Cor decreases similarly in both, indicating that most of the loss is
> due to the lower number of observations. Points: median; error bars: interquartile range over 20
> random draws per sample.

The earlier simulated *dysregulated* mixture (χ = 0.1, run
`inverted_subpopulation_mixing_dysregulated_20260830_111402.json`; pure 4.08 / 3.26,
mixture 29.68 — 7.3x the larger pure population) was dropped from the figure; the log
is still on disk if it is needed again.

---

## Panel A — simulated regulated sub-populations

UMAP of the 50/50 mixture of two inverted sub-populations at χ = 0.7, from
`inverted_subpopulation_mixing_20260830_105044.json`. χ = 0.7 places a pure
sub-population at GMP-Cor ~44, inside the range observed experimentally for
regulated samples (~30-50).

| | GMP-Cor |
|---|---|
| sub-pop. A | 43.70 |
| sub-pop. B | 44.05 |
| 50/50 mixture | **68.75** — 1.56x the larger pure population |

## Panel B — simulated sub-populations with different wiring

`simulations/rewired_mixture_umap_run.py`, run `rewired_mixture_umap_20261222_132625`. All
parameters are read from the panel A log (1,000 cells, 2,000 genes, χ = 0.7, same gene-mean
profile and network for population A). Population B keeps the gene means and has the same
modules (sizes, strengths, hubs), but the genes are reassigned to different modules, within
expression-rank bins of 20 genes. The correlation between the two networks is 0.01.

| | GMP-Cor (mean ± SD, 5 count draws) |
|---|---|
| population A | 43.5 ± 3.8 |
| population B | 44.7 ± 1.6 |
| 50/50 mixture | **23.7 ± 2.2** (0.54x the mean of the pure populations) |

- An uncoordinated population (χ = 0.1) with the panel A parameters gives 3.99 ± 0.47.
- On average 69% of a cell's 15 nearest UMAP neighbours come from its own population
  (panel A: 99.7%; 50% = fully mixed).
- One network and one rewiring. The pilot over six networks gave a similar ratio at 5%
  non-zero counts (0.56) but a larger loss at 1.2% (0.22); here 4.2% are non-zero. See
  `documents/second_revision/analyses/rewired_mixture_simulation.md`.

**Why not the earlier run.** `subpopulation_mixing_50_50_20260714_164733` (19.6 / 16.2 / 11.3) is
not a wiring-only comparison: its two populations also have independent gene means (Spearman
-0.02). Its UMAP therefore shows two clusters (95% same-population neighbours). Its pure
populations have 500 cells and its mixture 1,000. The cells regenerated from the logged seeds
on macOS give 20.1 / 18.4 / 15.6, so the original values were not reproduced
(`subpopulation_mixing_umap_20261222_132448`).

## Panel C — experimental counterpart

The VapC UMAP reproduced from `scripts/figures/figure5.py` panel C
(`scanpy/umap_coordinates_vapc.csv`). Only the two batches that were actually mixed —
**Exponential** (`C_EXP`) and **VapC-2h** (`C_T2`) — are drawn in colour and annotated;
VapC-5h and VapC-24h are drawn as a transparent grey backdrop (`color='0.6'`,
`alpha=0.25`) so they still give the embedding its shape without competing with the
annotated clusters. The panel carries **no legend** — the two coloured clusters are
named by their annotation boxes.

The two pure populations are the **published per-sample GMP-Cor** from
`results/data_metrics/data_metrics.csv` (column `sum_denoised_ev`) — the same numbers
reported per sample elsewhere in the manuscript. The mixture is computed by
`simulations/dataset_mixing_ratio_run.py` on those same two `data_for_paper` matrices
with the **full union gene panel and all cells** — no subsampling, no Fano cut — under
the paper's own exact-case reporter drop list (run
`dataset_mixing_ratio_20260830_131921`):

```bash
python simulations/dataset_mixing_ratio_run.py     --data-dir data_for_paper     --file1 Expira_biorep_t0A_filtered.csv --file2 VapC_biorep_t2A_filtered.csv     --gene-space union --n-genes 99999 --all-cells     --reporter-handling published --norm-sum 1 --repeats 3 --ratios 0.0 0.5 1.0
```

| | n | p | GMP-Cor | published |
|---|---:|---:|---:|---:|
| Exponential (`Expira_biorep_t0A`) | 994 | 1997 | 30.14 ± 1.10 | **32.72** ± 1.59 |
| VapC-2h (`VapC_biorep_t2A`) | 900 | 1793 | 28.96 ± 0.56 | **27.85** ± 0.89 |
| 50/50 mixture | 1894 | 2649 | **49.57 ± 1.15** | — |

The panel annotates the two **published** values and the computed mixture. Because the
full union panel is used without a Fano cut, each pure population is effectively
evaluated on its own genes again — the other dataset's exclusive genes are all-zero for
those cells and are dropped by `get_eig_dist`, leaving p = 1997 and 1793 — so both pure
points reproduce their published values to within the metric's own scatter. This is the
frame the earlier top-2000-Fano version failed to provide (there Exponential collapsed to
6.80 against a published 32.72).

With `--all-cells` the cell set is fixed, so the ± values above are scramble-draw noise,
not cell-sampling variability.

### What still inflates the mixture

The mixture exceeds both pure populations by 1.64x, but two of the reasons are
arithmetic rather than biological and should be stated with the number:

1. **More genes.** GMP-Cor is extensive in p (panel F). The mixture has 2649 genes
   against Exponential's 1997; scaling Exponential by 2649/1997 alone predicts ~40, i.e.
   most of the gap. Corrected for p, the elevation is roughly 1.2x.
2. **More cells.** n = 1894 against 994 and 900. A larger n lowers the Marchenko-Pastur
   edge (lambda*_scr 5.51 in the mixture against 7.11 and 5.97 in the pure points), which
   raises GMP-Cor for free.
3. **1508 of the 2649 union genes (57%) exist in only one dataset** and are structurally
   zero for every cell of the other, so the perfect separation (group-axis AUC = 1.000,
   separating mode PC1) is partly built in by the pairwise panel construction rather than
   by biology. The runner prints this count and repeats it in its summary.

dGMP for this mixture is 0.43 — 43% of its GMP-Cor disappears when each population is
centered on its own gene means.

The version of this comparison with all three points on one panel at matched n and p is
the `data_for_umap` run `dataset_mixing_ratio_20260830_122400` (Exp 18.66 ± 1.38,
VapC-2h 29.22 ± 4.20, mixture 40.00 ± 4.41, 1.37x, dGMP 0.53). Panel A is the
ground-truth version, where n and p are identical by construction.

### Reporter genes in the published values

Establishing the frame above surfaced a provenance issue in the published per-sample
numbers themselves. The paper's gene-removal list is **exact-case**
(`16s_mature`, `16s_unprocessed`, `LELOBEKK`, `kanR`, `mCherry`), but the
`data_for_paper` matrices do not agree on capitalisation:

- `Expira_biorep_t0A_filtered.csv` stores gene names in lower case, so **nothing in the
  drop list matches** and every reporter/plasmid gene survives: `ampr`, `gfp`, `kanr`,
  `laci`, `mcherry`, `tetr`. `laci` alone is **38.4%** of all counts in that matrix
  (ampr 6.2%, gfp 1.1%, kanr 1.0%).
- `VapC_biorep_t2A_filtered.csv` uses mixed case, so its `kanR` and `mCherry` **were**
  dropped.

The same code therefore filtered the two samples differently, and the published
Exponential value (32.72) includes a plasmid transcript that dominates its library.
Removing the reporters case-insensitively (`--reporter-handling clean`) gives
Exponential 24.96 and a mixture of 34.26. Panel C uses `published` so that it remains
comparable to `data_metrics.csv`, but the cleaner numbers are the defensible ones and
this affects the per-sample table, not just this figure.

The UMAP itself is the published embedding of all four batches and was **not**
recomputed on the 1000-cell subsets used for the GMP-Cor values; it is shown to
identify the populations, not as the input to the calculation.

## Panel D — cell subsampling, complete gene panel

`results/subsampling_experimental/logs/subsampling_experimental_2b_20260830_113604.json`
(key `per_size`). Cells drawn uniformly at random without replacement, 5 seeded draws
per size, the full gene panel retained at every size. Each arm is plotted as a
fraction of **its own** value at n = 1000, because the two arms are not comparable in
absolute units.

- **Exponential (sample_2b)** — `data_for_paper/sample_2b_filtered.csv`, 1041 cells x
  2071 genes, rRNA already removed.
- **Simulation (χ = 0.7)** — matched to that matrix's dimensions *and* sparsity
  (`inv_gamma_scale` 0.04, ~87 detected genes per cell against ~100 in the data).

The two curves agree within their draw-to-draw scatter at every size (0.766 vs 0.780 at
n = 500; 0.913 vs 0.944 at n = 800): real data follows the same scaling as the
simulation. The decline is driven by the Marchenko-Pastur edge rising as cells are
removed (λ*_scr 6.21 → 9.62 from n = 1000 → 500) rather than by any loss of structure —
the gene panel is fixed, p stays at 2058-2070 of 2071, and detection per cell is flat.

**Note on naming.** The panel legend reads "Experimental (regulated)", meaning a
transcriptionally *coordinated* sample as opposed to a dysregulated one. Note that
`sample_2b` is the **exponential-growth** sample (`exp` in `scanpy_shx.h5ad`) and not
the Reg-Arrest condition, which is `sample_13b` / `sample_15b` — the label should not be
read as "Reg-Arrest". See `documents/first_revision/analyses/gmp_cor_provenance_analysis.md` §2.

## Panel E — extended cell subsampling (Ma et al.)

`scripts/bacdrop_subsampling.py`, run `bacdrop_subsampling_20261220_131127`: untreated
*K. pneumoniae* MGH66 (GSM5456486), 9,037 cells with at least 30 UMIs, the 2,000 genes with the
highest mean expression, 10 random draws per size. Top: GMP-Cor per draw and mean ± SD. Bottom:
coefficient of variation between draws (13% at 500 cells, 9.7% at 1,000, 2.8% at 3,000, 0.7% at
8,000). Draws at large n share most of their cells, so their CV understates the sampling error.

## Panel F — gene subsampling at a fixed cell:gene ratio

`results/simulation_results/logs/subsampling_robustness_rho09_20260615_114715.json`
(Experiment 1 of `documents/first_revision/analyses/subsampling_analysis.md`). Cells and genes are subsampled
together to hold the cell:gene ratio at 1:2 (200c/400g … 1000c/2000g), which holds the
Marchenko-Pastur noise edge fixed and isolates the dependence on gene count.

- Left axis (blue): raw GMP-Cor, which is **extensive** — a proportional fit through the
  origin gives 0.0257 x genes.
- Right axis (grey): GMP-Cor per gene, invariant to ~7% across the 5x range.

This is the reason every comparison in this figure is made at a matched gene dimension,
and it is simulation-only: the experimental matrices have no spare gene dimension to
subsample at a fixed ratio while keeping enough cells.

## Panel G — pseudobulk

`results/pseudobulk_gmp_cor/raw/pseudobulk_gmp_cor_20261216_150151.csv` (20 draws per sample,
p/N = 2). Median and interquartile range (IQR) over the draws of all samples of a condition, as in
`scripts/pseudobulk_summary_no2b.py`. Reg-Arrest = 13b, 15b (40 draws); `sample_2b` is excluded
(`PSEUDOBULK_EXCLUDE`). Dis-Arrest (13a, 15a, VapC 24 h; 60 draws) is not plotted; its values are
given here for the response table.

| Cells per pool | Reg-Arrest | Reg-Arrest, single-cell control | Dis-Arrest |
|---|---|---|---|
| 1 | 27.0 (22.8–31.0) | 26.0 (23.2–28.9) | 2.6 (0.0–4.8) |
| 2 | 26.4 (20.7–31.2) | 22.4 (18.7–23.6) | 4.9 (0.1–5.2) |
| 5 | 12.2 (8.1–19.2) | 16.9 (12.2–21.6) | 4.9 (0.6–7.5) |
| 10 | 7.1 (3.1–10.6) | 11.2 (6.0–13.5) | 4.6 (0.7–10.1) |
| 20 | 3.3 (0.5–7.5) | 6.6 (4.1–8.3) | 4.0 (1.2–9.2) |

The IQR combines variation between draws with the difference between samples.

- These are the values of `response_draft_review.md`, section 1.7.
- The table in `Response_to_reviewers.docx` (2026-12-21) shows means over samples and includes
  `sample_2b`, so it does not match this panel.
- The samples differ. Pooled medians at 5 cells per pool are 8.0 (13b) and 19.3 (15b), so the
  combined median (12.2) lies between the two samples.

---

## Regenerating

```bash
python scripts/supplementary_figures/figure_s12.py
```

Reads only the source files listed above, all of which are committed run outputs — no
simulation is re-run and no matrix is re-analysed, so the figure is reproducible in
seconds. Every number in the figure now traces to a run log; nothing is hard-coded. If a
source run is regenerated, update the timestamped filenames at the top of the script
(`REG_LOG`, `WIRING_LOG`, `BACDROP_LOG`, `GENE_LOG`, `CELL_LOG`, `MIX_LOG`).

To regenerate the experimental mixing values themselves:

```bash
python simulations/dataset_mixing_ratio_run.py          # defaults match panel C
```

## Known cosmetic limits

- In panel C the VapC-2h annotation sits at the right edge of the point cloud and its
  connector crosses the cloud; the four batches overlap heavily in this embedding, so
  there is no fully clear placement.
- Row 1 panels carry ~34% vertical headroom to make space for the mixture box, so the
  point clouds occupy only the lower two-thirds of each panel.
