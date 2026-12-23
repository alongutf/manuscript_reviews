# Supplementary Figure SX: GMP-Cor on different platforms (number to be assigned)

Answers Reviewer 5, comment 2.4. Script: `scripts/supplementary_figures/figure_s_platforms.py` (formerly `figure_s_petri.py`, PETRI-seq only). Response: `documents/second_revision/responses/reviewer5_comment2_4_platforms_response.md`.

## Sample names

| Name in the figure | Dataset | Condition in the source study |
|---|---|---|
| Exponential 1 (PETRI-seq) | `WT_1hr_20220331` | Wild type, 1 h after dilution from an overnight culture |
| Exponential 2 (PETRI-seq) | `WT_1hr_20220527` | Same |
| Exponential 3 (PETRI-seq) | `wt_1hr_20231016` | Same |
| Stationary 1 (PETRI-seq) | `WT_stat_20220331` | Overnight stationary phase; the culture diluted to give Exponential 1 |
| Stationary 2 (PETRI-seq) | `t4_undil_WT_20210722` | Bioreactor culture after it reached stationary phase |
| Exponential E. coli (McNulty et al) | `adam_matrix_filtered2` | ProBac-seq, same name as in Extended Data Fig. S3A |
| Early / Mid- / Late exponential, Early stationary (MATQ-seq) | GSE218632, phases EEP / MEP / LEP / ESP | *Salmonella* SL1344 at OD 0.1 / 0.3 / 1.0 / 2.0 (Homberger et al., *mBio* 2023) |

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
- Detection rate of a cell = genes with at least one count / genes in that sample's matrix, as in Extended Data Fig. S5B. The panel sizes differ (1,463–2,007 genes). For MATQ-seq, the matrix for this panel has the 2,000 most highly expressed coding genes and "detected" means more than 5 reads. Summary: `results/platform_comparison/raw/platform_detection_rate_per_cell_summary.csv`.
- The McNulty value is 13.9 here and in the response table, but 13.8 in Extended Data Fig. S3A. The two come from different scrambles.

### MATQ-seq (panels G–L)

| Sample | Cells × genes | GMP-Cor, log-transformed, as in the figure (range, 10 scrambles) | GMP-Cor without log (range) | Median gene detection rate, 2,000 genes |
|---|---|---|---|---|
| Early exponential | 95 × 800 | 13.8 (12.5–15.7) | 4.2 (0.2–6.8) | 15.2% |
| Mid-exponential | 92 × 800 | 19.7 (17.2–21.1) | 9.9 (7.3–13.2) | 15.6% |
| Late exponential | 92 × 800 | 19.0 (17.6–22.3) | 8.7 (0–15.5) | 9.8% |
| Early stationary | 91 × 800 | 15.9 (13.0–18.8) | 1.5 (0–3.5) | 7.3% |

With any read counted as detection, the MATQ-seq rates are 22–27%.

- MATQ-seq counts are log-transformed (log1p at the median depth). Depth and number of detected genes are not regressed out; with that regression GMP-Cor is 7.9, 15.1, 12.6 and 12.3.
- Panel K puts matrices of different size and processing side by side: only MATQ-seq is log-transformed. Do not compare the values between platforms.
- The x-axis of G–J runs from 2 to 34; the eigenvalues lie between 2.9 and 29.0.
- The threshold is the largest eigenvalue of one scramble in A–F and the mean over 1,000 scrambles in G–J, where a single scramble varies more.
- Runs: `matq_seq_log_only_800genes_20261223_100738` (spectra, GMP-Cor, range over 10 scrambles) and `platform_matched_gmp_cor_20261223_095554` (only the MATQ-seq detection rates). The script checks that spectra, thresholds and stored values agree.

## Suggested legend

> **Supplementary Fig. SX. GMP-Cor on different single-cell platforms.** **(A–J)** Complementary cumulative distribution (CCDF) of the correlation eigenvalues λ. Light grey: eigenvalues below the threshold (dashed line), the largest eigenvalue of the scrambled data; blue: eigenvalues above it; black: scrambled data; n: number of cells. **(A–C)** PETRI-seq (split-pool), three wild-type *E. coli* cultures sampled 1 h after dilution from an overnight culture. **(D, E)** PETRI-seq, wild-type *E. coli* in stationary phase, from an overnight culture (Stationary 1) and a bioreactor culture (Stationary 2). **(F)** ProBac-seq (droplet), exponential *E. coli* (McNulty et al.). **(G–J)** MATQ-seq (plate-based), *Salmonella* Typhimurium at OD 0.1, 0.3, 1.0 and 2.0 (91–95 cells, 800 genes), analysed after a log transform of the normalised counts (Methods). **(K)** GMP-Cor of all samples. Bars: values shown in A–J; error bars: range over 10 scrambles. The MATQ-seq matrices are smaller (91–95 cells × 800 genes) than the others (992–1,000 cells × 1,463–2,007 genes) and only their counts were log-transformed, so values should not be compared between platforms. **(L)** Gene detection rate per cell, defined as the fraction of the genes in the matrix that are detected (1,463–2,007 genes; at least one UMI, or more than 5 reads for MATQ-seq). White circles: median; black bars: interquartile range. Blue: exponential samples; grey: stationary samples. Stationary PETRI-seq cells have a median of 11 and 24 mRNA UMIs, so their GMP-Cor of 0 can reflect the low counts and is not interpreted biologically. Data: Blattman et al. (2024), McNulty et al. (2023), Homberger et al. (2023).
