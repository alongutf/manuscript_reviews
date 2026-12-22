# Supplementary Figure SX: GMP-Cor on PETRI-seq data (number to be assigned)

Answers Reviewer 5, comment 2.4. Script: `scripts/supplementary_figures/figure_s_petri.py`.

## Sample names

| Name in the figure | Dataset | Condition in the source study |
|---|---|---|
| Exponential 1 (PETRI-seq) | `WT_1hr_20220331` | Wild type, 1 h after dilution from an overnight culture |
| Exponential 2 (PETRI-seq) | `WT_1hr_20220527` | Same |
| Exponential 3 (PETRI-seq) | `wt_1hr_20231016` | Same |
| Stationary 1 (PETRI-seq) | `WT_stat_20220331` | Overnight stationary phase; the culture diluted to give Exponential 1 |
| Stationary 2 (PETRI-seq) | `t4_undil_WT_20210722` | Bioreactor culture after it reached stationary phase |
| Exponential E. coli (McNulty et al) | `adam_matrix_filtered2` | ProBac-seq, same name as in Extended Data Fig. S3A |

- PETRI-seq data: Blattman et al., *Nature* 2024 (GSE229435).
- The stationary cultures are not called Reg-Arrest: their arrest time may differ from our Reg-Arrest samples, and their counts are too low to interpret GMP-Cor.
- Colours: exponential, steelblue (as in Extended Data Fig. S3); stationary, grey.
- "Exponential" cells were sampled 1 h after dilution, not after about 13 generations as in our data.

## Values

| Sample | Cells × genes | Median mRNA UMIs per cell | GMP-Cor (range, 10 scrambles) | Median gene detection rate (IQR) |
|---|---|---|---|---|
| Exponential 1 (PETRI-seq) | 1,000 × 1,967 | 340 | 8.1 (7.8–8.8) | 10.1% (8.6–11.4) |
| Exponential 2 (PETRI-seq) | 998 × 1,971 | 303 | 6.2 (4.9–6.8) | 9.3% (8.1–10.8) |
| Exponential 3 (PETRI-seq) | 997 × 1,952 | 235 | 5.4 (3.8–5.9) | 7.1% (6.1–8.7) |
| Stationary 1 (PETRI-seq) | 995 × 1,463 | 11 | 0.0 (0.0–0.0) | 0.6% (0.5–0.9) |
| Stationary 2 (PETRI-seq) | 992 × 1,797 | 24 | 0.0 (0.0–0.2) | 1.2% (0.9–1.7) |
| Exponential E. coli (McNulty et al) | 998 × 2,007 | 347 | 13.9 (12.9–14.6) | 9.9% (8.7–11.7) |

- Spectra and GMP-Cor come from the stored run `petri_seq_rebuttal_figure_20261217_153814`; they were not recomputed. The script checks that the matrices, spectra and stored values agree.
- Detection rate of a cell = genes with at least one count / genes in that sample's matrix, as in Extended Data Fig. S5B. The panel sizes differ (1,463–2,007 genes). Summary: `results/petri_seq/raw/petri_seq_detection_rate_per_cell_summary.csv`.
- The McNulty value is 13.9 here and in the response table, but 13.8 in Extended Data Fig. S3A. The two come from different scrambles.

## Suggested legend

> **Supplementary Fig. SX. GMP-Cor analysis of PETRI-seq data.** **(A–F)** Complementary cumulative distribution (CCDF) of the correlation eigenvalues λ. Light grey: eigenvalues below the largest eigenvalue of the scrambled data (dashed line); blue: eigenvalues above it; black: scrambled data. **(A–C)** PETRI-seq, three wild-type *E. coli* cultures sampled 1 h after dilution from an overnight culture (Exponential 1–3, blue). **(D, E)** PETRI-seq, wild-type *E. coli* in stationary phase, from an overnight culture (Stationary 1) and a bioreactor culture (Stationary 2) (grey). **(F)** ProBac-seq, exponential *E. coli* (McNulty et al.). **(G)** GMP-Cor of each sample. Bars: values shown in A–F; error bars: range over 10 independent scrambles. **(H)** Gene detection rate per cell, defined as the fraction of the genes in the matrix with at least one count. White circles: median; black bars: interquartile range. Stationary cells have a median of 11 and 24 mRNA UMIs per cell and a detection rate of about 1%, compared with 7–10% in exponential cells. Their GMP-Cor of 0 can therefore reflect the low counts and is not interpreted biologically. PETRI-seq data are from Blattman et al. (2024). PETRI-seq matrices contain the 1,000 cells with the most total UMIs and up to 2,000 protein-coding genes with the highest mean expression.
