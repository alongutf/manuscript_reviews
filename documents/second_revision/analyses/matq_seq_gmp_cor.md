# GMP-Cor on MATQ-seq (plate-based platform): Reviewer #5, comment 2.4

**Question.** Does GMP-Cor detect correlation structure in plate-based bacterial scRNA-seq?
**Answer.** Partly. With 800 genes in every matrix, the manuscript pipeline finds correlation shared by many cells in the two earlier growth phases (EEP 4.2, MEP 9.9), but in LEP the signal comes mostly from single cells and in ESP it is not above the null. After a log transform, all four phases show it (13.8–19.7; cell-quality null, 95% quantile, 1.7–2.5). Part of this follows cell quality: with depth and detection regressed out it is 7.9–15.1, still above the null. The log versions were added after the first result was seen. **The manuscript figure and response use the log transform without regression** (authors' decision, 2026-12-23) and report the regression as a limitation.
**Manuscript figure:** panels G–L of `scripts/supplementary_figures/figure_s_platforms.pdf`; response in `../responses/reviewer5_comment2_4_platforms_response.md`.
**Full analysis figure:** `results/matq_seq/figures/matq_seq_figure_800genes_20261223_095011.{svg,png}`. The first result table below uses the 5% detection filter, with different gene numbers per matrix.

## Data
- Improved MATQ-seq, *Salmonella* SL1344 (Homberger et al. 2023, *mBio*, doi:10.1128/mbio.03557-22; GEO GSE218632). Read counts, no UMIs.
- 96 cells at each of OD 0.1, 0.3, 1.0 and 2.0 (EEP, MEP, LEP, ESP); 24 cells of each phase in each library set.
- The authors' outlier rule (> 2 SD in detected features) removes 14 cells; 91–95 per phase remain. Their 15th cell, chosen on a PCA, was not identified.
- Imdahl et al. 2020 (GSE119888) was not analysed: 19–27 cells per condition is too few (see "Cell number").

## Result

| | EEP | MEP | LEP | ESP |
|---|---|---|---|---|
| Cells × genes | 95 × 1,591 | 92 × 1,614 | 92 × 1,019 | 91 × 840 |
| **Manuscript pipeline:** GMP-Cor | 5.1 | 23.4 | 6.1 | 0.4 |
| permutation p (1,000 scrambles) | 0.025 | 0.001 | 0.009 | 0.28 |
| cells carrying the leading mode | 7.4 | 1.3 | 3.5 | 3.1 |
| part from modes shared by ≥ 5 cells | 5.1 | 8.3 | 0 | 0 |
| **Log, depth and detection regressed out:** GMP-Cor | 18.5 | 28.8 | 23.1 | 16.5 |
| cell-quality null, mean (95% quantile) | 5.0 (7.2) | 4.3 (6.5) | 2.3 (3.5) | 1.3 (2.2) |
| p against that null (100 data sets; minimum 0.01) | 0.01 | 0.01 | 0.01 | 0.01 |
| cells carrying the leading mode | 27 | 38 | 16 | 23 |

- **Cell-quality null:** randomised data that keep the number of genes per cell and of cells per gene.
- **Why the linear pipeline fails here:** without UMIs, amplification gives a few genes very large counts in single cells. Pearson correlation on linear values follows them.
- **Robustness of the log result:** 14.7–32.5 when any library set is left out; 15.0–24.7 with set effects removed; 10.9–28.9 at equal depth.
- **Adjacent genes** correlate at 0.23–0.26, genes 50 positions apart at 0.00. Operons share transcripts, so this shows that the data hold real structure, not regulation as such.
- **Detected / not detected only:** co-detection exceeds the cell-quality null in MEP, LEP and ESP (p = 0.01) but not in EEP (p = 0.15).

## References at the same cell number (91 cells, genes in ≥ 5% of cells; median of draws)

| | Manuscript pipeline | Log, regressed |
|---|---|---|
| Reg-Arrest (`2b`, `13b`, `15b`) | 28.2, 17.3, 44.6 | 20.1, 15.9, 41.7 |
| Dis-Arrest (`13a`, `15a`) | 2.0, 0 | 0.7, 0.0 |
| Exponential, ProBac-seq (Expira without *ampr/laci/gfp*, McNulty) | 0, 5.9 | 0, 3.5 |
| Exponential, PETRI-seq (3 cultures) | 7.0, 4.9, 3.5 | 1.9, 1.2, 0.7 |

Reg-Arrest stays above Dis-Arrest at 91 cells in both versions.

## Equal gene numbers
In the tables above the gene number differs because genes are kept if detected in ≥ 5% of each matrix's own cells. GMP-Cor grows with gene number, so the comparison was repeated with the 800 genes of highest mean expression in every matrix (91 cells, median of 12 draws).

| | EEP | MEP | LEP | ESP | Reg-Arrest | Dis-Arrest | Exp. ProBac-seq | Exp. PETRI-seq |
|---|---|---|---|---|---|---|---|---|
| Manuscript pipeline | 4.5 | 10.0 | 9.0 | 1.4 | 28.9, 25.0, 35.3 | 4.2, 0.5 | 0, 5.9 | 8.0, 7.7, 7.4 |
| cells carrying the leading mode | 7 | 37 | 1 | 1 | 42, 17, 21 | 2, 2 | 1, 19 | 2, 3, 2 |
| Log, regressed | 7.8 | 15.2 | 12.5 | 12.2 | 12.8, 24.8, 30.1 | 4.0, 0.9 | 0.8, 3.3 | 3.0, 2.7, 1.8 |

- The conclusions hold, but the log-scale MATQ-seq values fall from 16–29 to 8–15, and EEP is no longer above ESP.
- With 800 genes the manuscript pipeline does find a population-wide mode in MEP (37 cells).
- Without a detection filter, the Dis-Arrest signal comes from modes carried by about 2 cells.
- Figure run (all 91–95 cells, 1,000 scrambles, cell-quality null rerun at 800 genes; `scripts/matq_seq_figure_800genes.py`):

| | EEP | MEP | LEP | ESP |
|---|---|---|---|---|
| Manuscript pipeline: GMP-Cor (part from modes shared by ≥ 5 cells) | 4.2 (4.2) | 9.9 (9.9) | 8.7 (1.1) | 1.5 (0) |
| p, scrambled; p, cell-quality null | 0.003; 0.01 | 0.001; 0.01 | 0.004; 0.01 | 0.095; 0.06 |
| cells carrying the leading mode | 8 | 37 | 1 | 1 |
| Log, regressed: GMP-Cor | 7.9 | 15.1 | 12.6 | 12.3 |
| cell-quality null, mean (95% quantile) | 0.8 (1.6) | 0.6 (1.3) | 1.2 (2.3) | 1.1 (2.4) |
| p, scrambled; p, cell-quality null | 0.001; 0.01 | 0.001; 0.01 | 0.001; 0.01 | 0.001; 0.01 |
| cells carrying the leading mode | 39 | 45 | 31 | 24 |

- Log transform only, same cells and genes (`scripts/matq_seq_log_only_800genes.py`; used in the manuscript figure):

| | EEP | MEP | LEP | ESP |
|---|---|---|---|---|
| Log only: GMP-Cor | 13.8 | 19.7 | 19.0 | 15.9 |
| cell-quality null, mean (95% quantile) | 1.5 (2.5) | 0.8 (1.7) | 1.1 (2.3) | 0.9 (2.2) |
| p, scrambled; p, cell-quality null | 0.001; 0.01 | 0.001; 0.01 | 0.001; 0.01 | 0.001; 0.01 |
| cells carrying the leading mode | 25 | 41 | 27 | 23 |
| leading mode, abs. Spearman with detected genes; depth | 0.78; 0.42 | 0.54; 0.33 | 0.49; 0.53 | 0.42; 0.64 |

- The cell-quality null keeps the number of genes per cell, not the depth, so it does not rule out a depth effect.
- `scripts/matq_seq_equal_genes.py` → `results/matq_seq/{raw,logs}/matq_seq_equal_genes_20261223_094707.*`

## One common `norm_sum` (log only, 800 genes)
The figure scales each phase to its own median reads per cell. With the same value in all phases (1,000 scrambles, same scrambles for every row; small differences from the figure are scramble noise):

| `norm_sum` | EEP | MEP | LEP | ESP |
|---|---|---|---|---|
| own median (figure) | 13.9 | 19.8 | 19.1 | 16.0 |
| 10,000 | 8.1 | 16.0 | 11.5 | 5.8 |
| 58,623 (lowest phase median) | 11.1 | 18.4 | 18.8 | 16.0 |
| 100,000 | 12.1 | 19.0 | 21.3 | 19.9 |
| 116,910 (median of all cells) | 12.4 | 19.2 | 22.1 | 21.1 |
| 232,831 (highest phase median) | 13.9 | 20.3 | 25.3 | 26.7 |
| 1,000,000 | 17.1 | 22.8 | 31.0 | 36.4 |

- Detection of correlation does not depend on the choice: p ≤ 0.002 everywhere, leading mode in 23–45 cells.
- The size of GMP-Cor and the order of the phases do. ESP is lowest at 10,000 and highest from 232,831.
- `scripts/matq_seq_common_norm_sum.py` → `results/matq_seq/{raw,logs}/matq_seq_common_norm_sum_20261223_101554.*`

## Do not claim
- **That the manuscript pipeline works on MATQ-seq in general.** It does so in EEP and MEP with 800 genes, not in LEP or ESP. The result in all four phases needs the modified pipeline.
- **Differences between growth phases.** Gene number (840–1,614) and depth (53,000–252,000 reads) differ, and on the log scale the order of the phases depends on `norm_sum`.
- **Differences between platforms.** Reads and UMIs are not on one scale.
- **The whole log-only or rank value as biological signal.** Without the regression it partly follows cell quality (|rho| with depth or detected genes 0.28–0.77 with the 5% filter, 0.33–0.78 with 800 genes). State this wherever the log-only values are shown.
- **Results with genes detected by > 0 reads.** About half to two thirds of the non-zero counts are ≤ 5 reads, and that panel gives 1–3-cell modes.

## Cell number
Exploratory subsampling, not saved in the repository: without a detection filter, `sample_15a` (GMP-Cor 0 at 1,000 cells) gives medians of 61–87 at 19–27 cells, from modes carried by one cell. At 23 cells the leading modes are carried by about 3–7 cells even with the 5% filter.

## Files
- `scripts/matq_seq_gmp_cor.py` → `results/matq_seq/{raw,logs}/matq_seq_gmp_cor_20261223_093741.*` (pipeline fixed beforehand, 13 variants)
- `scripts/matq_seq_technical_checks.py` → `results/matq_seq/{raw,logs}/matq_seq_technical_checks_20261223_093904.*` (post hoc)
- `scripts/matq_seq_gmp_cor_figure.py` → `results/matq_seq/figures/matq_seq_gmp_cor_20261223_093741.{svg,png}`
- `scripts/matq_seq_log_figure.py` → `results/matq_seq/{figures,raw,logs}/matq_seq_log_figure_20261223_094444.*` (same figure, spectra on the log-scale version; GMP-Cor 18.9, 28.5, 22.9, 16.5 with 1,000 scrambles, so it differs slightly from the table)
- `scripts/matq_seq_log_only_800genes.py` → `results/matq_seq/{raw,logs}/matq_seq_log_only_800genes_20261223_100738.*` (post hoc; the run `_100553` has the same values without spectra)
- `scripts/matq_seq_export_matrices.py` → `matq-seq_data/` (the filtered 800-gene matrices) and `results/matq_seq/{raw,logs}/matq_seq_export_validation_20261223_101309.*` (GMP-Cor recomputed from the files with `get_eig_dist`)
- Input (gitignored): `data/external/MATQ_seq_GSE218632/raw/`, downloaded from GEO on 2026-12-23; checksums in the log.
