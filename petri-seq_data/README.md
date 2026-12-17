# PETRI-seq comparison matrices (Reviewer #5, comment 2.4a)

These are the exact matrices behind the rebuttal figure `results/petri_seq/figures/petri_seq_rebuttal_figure_20261217_153814.{svg,png}`. The figure compares PETRI-seq with ProBac-seq.

## Format

- One CSV per dataset, in the same format as `data_for_paper/`:
  - rows are cells (barcodes), columns are genes;
  - values are integer UMI counts;
  - the first column holds the cell barcodes.
- `datasets.csv` lists every file with its size, depth, sparsity and GMP-Cor.
  - `gmp_cor_seed0` is recomputed from the saved file, with scramble seed 0.
  - `match = True` means this recomputed value equals the figure's value to within 1e-6.

## Datasets

| File | Platform | Condition | Cells × genes |
|---|---|---|---|
| `WT_1hr_20220331.csv` | PETRI-seq | Wild-type MG1655, 1 h after dilution from overnight (culture 1) | 1000 × 1967 |
| `WT_1hr_20220527.csv` | PETRI-seq | Same, culture 2 | 998 × 1971 |
| `wt_1hr_20231016.csv` | PETRI-seq | Same, culture 3 | 997 × 1952 |
| `WT_stat_20220331.csv` | PETRI-seq | Wild type, overnight stationary phase (the culture diluted for culture 1) | 995 × 1463 |
| `t4_undil_WT_20210722.csv` | PETRI-seq | Wild type, bioreactor culture after it reached stationary phase | 992 × 1797 |
| `adam_matrix_filtered2.csv` | ProBac-seq | Wild-type exponential (McNulty et al.); the Fig. 2 matrix, an unchanged copy of `data_for_paper/adam_matrix_filtered2.csv` | 998 × 2007 |

PETRI-seq populations come from Blattman et al., *Nature* 2024 (GEO GSE229435). Conditions are taken from the GEO sample records and the paper's Methods.

## How the PETRI-seq matrices were made

Script: `scripts/petri_seq_rebuttal_figure.py`, which uses `a2_matrix()` in `scripts/petri_seq_summary_figure.py`.

1. **Raw counts.** Raw (not downsampled) counts for one population come from `GSE229435_seurat_full_with_CFT.rds`. They are read either from the per-population CSVs in `rnaseq_correlations/data/tavazoee_2024/` or from the mtx export of `scripts/petri_seq_2024_export.R`.
2. **Cells.** The top 1000 cells by total UMIs are kept, with the lumped rRNA feature included in the ranking. This matches the manuscript, which ranks cells with 16S included. Uses `filter_by_umi_count(0, 10000, target_cells=1000)`.
3. **Features.** rRNA and non-coding features are removed with `remove_non_protein_coding_genes` (biotype map from `rnaseq_correlations/filtered_data/biotype_map_syn.csv`).
4. **Genes.** The top 2000 genes by mean expression are kept, with `filter_by_mean_expression(target_number=2000)`. The cut-off is a value threshold, so genes tied at it are all dropped and fewer than 2000 can remain.
5. **No detection filter is applied.** The stationary matrices keep genes detected in 3 or fewer cells (766 and 318 genes).

## How GMP-Cor is computed

GMP-Cor is computed with `get_eig_dist(norm=True, norm_method='sum', norm_sum=1)` from the `rnaseq_correlations/src` library:
- normalise each cell to sum 1;
- z-score each gene;
- scramble each column once.

GMP-Cor is the sum of (λ − λ_max^scr) over the eigenvalues above the scrambled maximum.

## Regenerating these files

From `scripts/`:

```
python petri_seq_rebuttal_figure.py --export ../results/petri_seq/raw/petri_seq_rebuttal_figure_20261217_153814.csv
```

This rewrites the CSVs and `datasets.csv` and re-checks them against the figure run.
