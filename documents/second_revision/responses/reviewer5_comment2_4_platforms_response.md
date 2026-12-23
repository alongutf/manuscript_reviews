# Reviewer #5, comment 2.4: response draft (PETRI-seq and MATQ-seq)

Draft of 2026-12-23. Replaces the 2.4 answer in `Response_to_reviewers.docx`, which covers PETRI-seq only. Figure: `scripts/supplementary_figures/figure_s_platforms.pdf`.

## Reviewer comment

> 2.4 To substantiate the applicability of GMP-Cor, the authors have included additional external datasets. However, the authors' claim that datasets obtained by Ma et al. are substantially different can not be supported. Of note, whereas ProBac-seq relies on targeted probe hybridization, BacDrop uses random-primed reverse transcription, however both methods still rely on the 10x Chromium droplet single-cell platform. For broader generalizability, other data sets such as data sets based on SpLiT-seq or MATQ-seq should be used instead.

## Response

We agree that BacDrop and ProBac-seq use the same droplet platform and differ only in chemistry. We corrected the text and analysed data from two other platforms (new Supplementary Fig. SX): PETRI-seq, a split-pool method like SPLiT-seq, and MATQ-seq, a plate-based method.

**PETRI-seq (Blattman et al., 2024).** The pipeline was applied unchanged, at the matrix size used in the manuscript (about 1,000 cells × 2,000 genes).
- Three exponential cultures gave GMP-Cor 5.4–8.1. The ProBac-seq exponential dataset of McNulty et al. gave 13.9 at similar depth.
- Two stationary-phase samples gave 0. Their cells have a median of only 11 and 24 mRNA UMIs, so we do not interpret this value.

**MATQ-seq (Homberger et al., 2023).** We used the improved protocol's *Salmonella* dataset, with 96 cells in each of four growth phases (91–95 after the authors' quality filter). The first bacterial MATQ-seq dataset (Imdahl et al., 2020) has only 19–27 cells per condition, too few for this analysis. MATQ-seq required the following adaptations:

| Adaptation | Reason |
|---|---|
| 800 most highly expressed genes instead of about 2,000 | With about 90 cells, many of the remaining genes are detected in very few cells. GMP-Cor depends on gene number, so we used the same number in all four growth phases. |
| A gene counts as detected above 5 reads | This is the detection limit of the original authors. About half to two thirds of the non-zero counts are at or below it. |
| Log transform of the normalised counts | MATQ-seq has no UMIs. Genes with very high read counts in single cells, as expected from amplification, dominate correlations on a linear scale. |
| A second null model that keeps the number of genes per cell and of cells per gene | It measures how much GMP-Cor differences in gene detection between cells alone can produce. |

Results with the log-transformed counts:

| MATQ-seq, 800 genes | Early exponential | Mid-exponential | Late exponential | Early stationary |
|---|---|---|---|---|
| Cells | 95 | 92 | 92 | 91 |
| GMP-Cor (p) | 13.8 (0.001) | 19.7 (0.001) | 19.0 (0.001) | 15.9 (0.001) |
| Second null model: 95% quantile of GMP-Cor | 2.5 | 1.7 | 2.3 | 2.2 |

GMP-Cor detected correlation in all four phases. The leading mode was shared by 23–41 cells, and GMP-Cor was more than 5 times the 95% quantile of the second null model in every phase.

We introduced the log transform after the unchanged pipeline had given an incomplete result: GMP-Cor 4.2, 9.9, 8.7 and 1.5, not significant in early stationary phase (p = 0.095), and in late exponential phase mostly from modes carried by fewer than 5 cells.

**Limitations.**
- **Cell number.** The MATQ-seq matrices have about 90 cells, well below the roughly 1,000 cells needed for a reproducible GMP-Cor (see our answer to comment 2.3). We therefore use them to test whether correlation is detectable, not to estimate its strength.
- **Cell quality.** The leading mode is correlated with the number of detected genes (|ρ| = 0.42–0.78) and with sequencing depth (|ρ| = 0.33–0.64), so part of the signal may be technical. When both were regressed out of each gene, GMP-Cor fell by 22–43% to 7.9–15.1 and remained significant in all four phases (p = 0.001).
- **No comparison between platforms.** Supplementary Fig. SXK shows all samples together, but the MATQ-seq values come from smaller matrices (about 90 cells × 800 genes, against about 1,000 × 2,000) and from log-transformed counts. The datasets also differ in species, depth and count type (UMIs or reads). The bars show whether correlation was detected, not which platform or species has more.
- **No comparison between MATQ-seq growth phases.** Median sequencing depth differs up to 3.6-fold between them.
- **No arrest conditions.** Neither dataset includes a disrupted arrest, so they do not test the difference between Reg-Arrest and Dis-Arrest on another platform.

These analyses show that correlation above the null can be detected in split-pool and plate-based data. They also show that data without UMIs need a log transform, and that absolute GMP-Cor values should be compared only within one platform, at equal matrix size and with the same processing.

**Changes:** new Supplementary Fig. SX; corrected description of Ma et al. (lines [X–Y]); Methods (lines [X–Y]); one sentence in the Results and one in the Discussion (lines [X–Y]).

---

## Proposed manuscript text

**Results:**
> GMP-Cor also detected correlations above the scrambled null in data from two non-droplet platforms: PETRI-seq, a split-pool method, and MATQ-seq, a plate-based method that required a log transform (Supplementary Fig. SX).

**Discussion:**
> GMP-Cor depends on the number of cells and genes, on sequencing depth and on data processing. Absolute values should therefore be compared only within one platform, between matrices of equal size. Data without UMIs, such as MATQ-seq, require a log transform, and part of their signal can reflect differences in cell quality.

**Methods:**
> **MATQ-seq.** Read counts of *Salmonella* Typhimurium SL1344 (Homberger et al. 2023) were obtained from GEO (GSE218632). Cells whose number of detected features (> 5 reads) deviated by more than 2 SD from the mean of their growth phase were removed (14 of 384). rRNA, tRNA and sRNA genes were removed, and the 800 genes with the highest mean normalised expression were kept in each growth phase. Counts were normalised to the total per cell, scaled to the median depth and transformed as log(x + 1), and each gene was standardised. GMP-Cor was computed as for the other datasets, with the mean largest eigenvalue of 1,000 scrambled matrices as threshold. For the second null model, the positions of the non-zero counts were randomised while keeping the number of genes per cell and of cells per gene, the non-zero counts of each gene were reassigned at random, and the data were processed in the same way (100 datasets). To test the effect of cell quality, each gene was regressed on the log depth and the number of detected genes (> 5 reads) of the cell, and GMP-Cor was recomputed from the residuals.

---

## Notes for the authors (not for the letter)

- **Panel K shows values that are not comparable between platforms.** The reviewer may read the MATQ-seq bars as similar to McNulty et al. (13.9). The legend and the response both say that matrix size and processing differ. Without the log transform, the MATQ-seq values are 4.2, 9.9, 8.7 and 1.5.
- **Why the regression is still mentioned:** the figure and the table use the log transform only. The second null model keeps the number of detected genes per cell but not the sequencing depth, so it does not rule out a depth effect. The regression under "Cell quality" covers this.
- **"Three exponential cultures":** I did not write "independent", because an earlier note calls the March and May 2022 samples technical replicates (`response_draft_review.md`, 1.6). Please confirm.
- **The 800-gene panel** was also chosen after the first run, which used a 5% detection filter. The conclusions were similar (`analyses/matq_seq_gmp_cor.md`). Say so if asked.
- **If the reviewer insists on SPLiT-seq itself:** microSPLiT (*B. subtilis* growth curve, GSE151940) is the direct choice. It has not been analysed.
- **p-values:** 1,000 scrambles, so 0.001 is the lowest possible value. For PETRI-seq at full size only 10 scrambles were run, so no p-value is quoted.

**Sources**

| Numbers | File |
|---|---|
| MATQ-seq GMP-Cor (log), p, null, modes, correlation with cell quality; error bars (panel K) | `results/matq_seq/raw/matq_seq_log_only_800genes_20261223_100738*` |
| MATQ-seq without log, and with regression | `results/matq_seq/raw/matq_seq_figure_800genes_20261223_095011.csv` |
| MATQ-seq detection rates (panel L) | `results/platform_comparison/raw/platform_matched_gmp_cor_20261223_095554*.csv` |
| PETRI-seq and McNulty at full size | `results/petri_seq/raw/petri_seq_rebuttal_figure_20261217_153814.csv` |
| Counts ≤ 5 reads (46–69% of non-zero coding counts), depth per phase | inspection of GSE218632 on 2026-12-23; per-cell depth in `results/matq_seq/raw/matq_seq_gmp_cor_20261223_093741_cells.csv` |
