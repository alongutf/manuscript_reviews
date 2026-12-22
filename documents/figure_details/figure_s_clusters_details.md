# Supplementary Figure SX: GMP-Cor per cluster of Fig. 1H (number to be assigned)

Answers Reviewer 5, comment 2.3. Script: `scripts/supplementary_figures/figure_s_clusters.py`.
Layout follows the Dis-Arrest-only cluster figure of the first revision (`scripts/dis_arrest_cluster_figure.py`).

## Values

| Cluster | Cells | Reg-Arrest | Dis-Arrest | Median mRNA counts per cell | GMP-Cor, median (range) |
|---|---|---|---|---|---|
| 0 | 2,315 | 1,149 (49.6%) | 1,166 (50.4%) | 26 | 1.4 (1.0–2.6) |
| 1 | 815 | 785 (96.3%) | 30 (3.7%) | 131 | 56.5 (52.9–58.3) |
| 2 | 870 | 66 (7.6%) | 804 (92.4%) | 60 | 0.0 (0.0–0.02) |

Counts per cell are over the 1,380 shared genes.

Panel C shows the Reg-Arrest and Dis-Arrest percentages of this table. Each condition contributes 2,000 cells, so the percentages are not affected by unequal sampling.

## Calculation

- Run: `results/cluster_gmp_cor/cluster_gmp_cor_fig1h_no2b_clusters_20261222_164403.{txt,csv,json}`. Command: `python scripts/cluster_gmp_cor_fig1h.py --exclude-2b --clusters-only --n 800 --draws 10 --jobs 12`.
- One calculation per whole cluster, 10 random draws of cells each, 10 scrambles per draw.
- **`sample_2b` is excluded** from GMP-Cor and from the plot. The UMAP and the clusters are those of Fig. 1H, which were computed with it.
- **Matrix size: 800 cells × 1,380 genes**, not 1,000 × 2,000:
  - Clusters 1 and 2 have only 815 and 870 cells. The same number was used for all three because GMP-Cor depends on the number of cells.
  - 1,380 genes are shared by the filtered matrices of the four samples (16S and reporter genes removed). For the other genes, counts of all plotted cells are not available in this repository. Filling them with zeros would create false correlations between samples.
  - Genes with no counts in a draw are dropped, which leaves a median of 1,363, 1,380 and 1,371 genes in clusters 0, 1 and 2.
- Draws of 800 share nearly all cells of clusters 1 and 2, so their ranges understate the sampling uncertainty.
- The values are not comparable with matrices of 1,000 × 2,000.

## Suggested legend

> **Supplementary Fig. SX. GMP-Cor of the clusters in Fig. 1H.** **(A)** UMAP of the Reg-Arrest and Dis-Arrest cells shown in Fig. 1G,H (n = 4,000 cells, two samples per condition), coloured by Leiden cluster. Boxes: GMP-Cor of each cluster, computed on all its cells regardless of condition (median of 10 random draws of 800 cells; the same 1,380 genes for all clusters). Ranges over draws: cluster 0, 1.0–2.6; cluster 1, 52.9–58.3; cluster 2, 0.0–0.02. **(B)** The same UMAP coloured by condition. **(C)** Percentage of Reg-Arrest and Dis-Arrest cells in each cluster (colours as in B). Numbers above the bars: cells per cluster. The median number of mRNA counts per cell is 26, 131 and 60 in clusters 0, 1 and 2.
