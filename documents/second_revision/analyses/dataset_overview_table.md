# Dataset overview table (Reviewer #5, comment 2.3)

- Table: `documents/second_revision/supplementary_table_datasets.xlsx` (sheets: single-cell, bulk, notes)
- Script: `scripts/dataset_overview_table.py`. It computes cells, genes and UMIs from the analysed matrices and reads GMP-Cor and p from the stored results. Edit the script, not the xlsx, or edits are lost on the next run.

## How each selection rule was established

| Datasets | Rule | Evidence |
|---|---|---|
| Reg-Arrest 1 (2b) | 800–20,000 total UMIs | Call in the git history of `analysis_notebook.ipynb` (repo `rnaseq_correlations`). All 1,041 barcodes in the range of the published cells (802–19,635) are in the matrix. |
| Dis-Arrest 4A, 4B (13a, 15a) | 400–20,000, 1,000 drawn at random | Reproduced exactly: cells 1,000/1,000 in both, genes 2,042/2,042. |
| Reg-Arrest 2A, 2B (13b, 15b) | 200–10,000, 1,000 drawn at random | Limits from the git history; lowest published total is 201 in both; genes 2,023/2,023. The random draw itself was not reproduced (15b: 881 of 1,000 cells, as expected by chance). |
| VapC (4 matrices) | Top 900 cells, top 1,800 genes | Recipe in `figure_5.ipynb` reproduces all cells and genes. The cutoff that gave the 963–1,181 called cells is not recorded. UMI cutoffs refer to the called-cell matrices, which include GFP, lacI and ampR. |
| Exponential 1 | At least 2 ampR UMIs | No retained cell has 0 or 1 ampR UMIs (74 have 2), and the notebook history reads `filtered_by_ampr_EXPira_biorepIra_t0A.csv`. **The total-UMI cutoff was not found.** |
| Dis-Arrest 1A, 1B, 2, 3 | – | **Not found.** The unfiltered matrices are not on this machine. The gene rule (top 2,000 by Fano factor) is inferred from the gene numbers (1,999–2,000 before kanR and mCherry were removed). |
| McNulty et al. | Top 1,000 cells; genes with > 20 UMIs | Reproduces 998/998 cells; the gene rule separates the kept and dropped genes without overlap. |
| Ma et al. (2 matrices) | At least 15 / 38 UMIs | Inferred: 150 and 76 cells lie exactly at the minimum. |
| PETRI-seq, MATQ-seq, MGH66, PC9 | | Scripts and logs in this repository. |

## To check before submission

- Fill in the five yellow cells.
- **The Methods do not match the table.** They describe one procedure for all samples (one threshold per condition, 1,000 random barcodes, top 2,000 genes by Fano factor). That holds only approximately for 13a/15a and 13b/15b. The VapC samples use the top 900 cells and 1,800 genes, 2b uses all cells, Exponential 1 was preselected on ampR, and the McNulty genes were selected by expression, not Fano factor.
- **Strains.** Dis-Arrest 1A–3 are listed as KLYR, following the Methods. Exponential 1 is listed as MG1655 with the S*GFP plasmid, because of its lacI and ampR counts. The bulk VapC-experiment strains also follow the Methods. Please confirm.
- **Very low counts.** Because the limits include 16S rRNA, some Reg-Arrest 2A and 2B cells have only 1 UMI in the analysed matrix.
- **PC9.** UMIs and median genes per cell are n/a: the count matrices are not in this repository (GEO GSE150949).
- **Detected entries** differ from `fraction_non-zero` in `data_metrics.csv` by at most 0.04 percentage points in six matrices. The table uses the values computed from the matrices.
- **PETRI-seq UMIs** are sums over the analysed genes (median 334, 297.5, 232, 10, 23). The response to 2.4 quotes all coding genes (340, 303, 235, 11, 24).
- The older table in `reviewer5_responses.docx` has the uncorrected Exponential 1 values (GMP-Cor 32.7, 113 UMIs, 41 genes; now 24.8, 62, 38).
