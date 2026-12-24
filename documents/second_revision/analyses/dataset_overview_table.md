# Dataset overview table (Reviewer #5, comment 2.3)

- Table: `documents/second_revision/supplementary_table_datasets.xlsx` (sheets: single-cell, bulk, notes)
- Script: `scripts/dataset_overview_table.py`. It computes cells, genes and UMIs from the analysed matrices and reads GMP-Cor and p from the stored results. A run overwrites the xlsx, including edits made in Excel. Pass another path (`python scripts/dataset_overview_table.py check.xlsx`) to compare first.
- Matrices outside this repository (MGH66, PC9): `scripts/dataset_overview_external_stats.py` reads the raw files in `rnaseq_correlations/data/deborah_data` and `Cancer_single_cell/sample_data` and writes `results/dataset_overview/external_cell_stats.csv`.
- Checked on 2026-12-24: the script gives the same content as the xlsx in every cell.

## How each selection rule was established

| Datasets | Rule | Evidence |
|---|---|---|
| Reg-Arrest 1 (2b) | 800–20,000 total UMIs | Call in the git history of `analysis_notebook.ipynb` (repo `rnaseq_correlations`). All 1,041 barcodes in the range of the published cells (802–19,635) are in the matrix. |
| Dis-Arrest 4A, 4B (13a, 15a) | 400–20,000, 1,000 drawn at random | Reproduced exactly: cells 1,000/1,000 in both, genes 2,042/2,042. |
| Reg-Arrest 2A, 2B (13b, 15b) | 200–10,000, 1,000 drawn at random | Limits from the git history; lowest published total is 201 in both; genes 2,023/2,023. The random draw itself was not reproduced (15b: 881 of 1,000 cells, as expected by chance). |
| VapC (4 matrices) | Top 900 cells, top 1,800 genes | Recipe in `figure_5.ipynb` reproduces all cells and genes. The cutoff that gave the 963–1,181 called cells is not recorded. UMI cutoffs refer to the called-cell matrices, which include GFP, lacI and ampR. |
| Exponential 1 | At least 2 ampR UMIs and > 95 total UMIs | Source: `rnaseq_correlations/data/filtered_by_ampr_EXPira_biorepIra_t0A.csv`, made by `save_data_for_Alon.ipynb` (ampR > 1). 15,358 barcodes have at least 2 ampR UMIs. The 994 with more than 95 UMIs are exactly the analysed cells; the highest dropped barcode has 95. Totals include ampR, lacI and GFP. The genes are the top 2,000 by Fano factor (1,997 without ties), minus ampR, lacI and GFP. |
| Dis-Arrest 1A, 1B, 2, 3 | > 43, > 40, > 64, > 61 and < 900 UMIs in protein-coding genes | Source: `rnaseq_correlations/data/adi_samples/SHX_biorep*.csv` (3,651, 54,124, 68,801 and 1,223 barcodes). Counting protein-coding genes and pseudogenes (`biotype_map_syn.csv`), these limits select exactly the analysed cells (967, 948, 1,000, 1,001). The limits were inferred from the data, not found in a script. The upper limit removed 4, 3, 1 and 5 barcodes; any value from 886 to 957 gives the same cells. There was no kanR filter: some analysed cells have no kanR UMIs. The genes are the top 2,000 protein-coding genes by Fano factor, up to ties at the cutoff. |
| McNulty et al. | Top 1,000 cells; genes with > 20 UMIs | Reproduces 998/998 cells; the gene rule separates the kept and dropped genes without overlap. |
| Ma et al. (2 matrices) | At least 15 / 38 UMIs | Source: `rnaseq_correlations/data/deborah_data` (`Ec_CDS.tsv`, `Abx2_S2_P1untreated_CDS.tsv`). All 1,181 and 1,352 barcodes at or above the limit are in the matrices and none below. The genes are exactly those detected in these cells. |
| PETRI-seq, MATQ-seq, MGH66, PC9 | | Scripts and logs in this repository. |
| Early Reg-Arrest (bulk) | 4 replicates at 480 min | Source: `rnaseq_correlations/data/casp480_count_data.csv`, samples CASP480_biorep1, 2, 3a and 3b ("Regulated-early" in `casp480_metadata.csv`), built by `bulk_analysis.ipynb` from the "casp 480min" count files. Not the 400/511/621 min time course (`time_in_casp_count_data.csv`). The number of replicates (4) was confirmed by the author. The raw count files are no longer at the path given in that notebook (`Adi_RNAseq/mapped/casp 480min/counts`), so the count file was not checked against them. |

## To check before submission

- **Exponential 1 cutoff.** The xlsx gives only "95< total UMIs; all cells kept". 1,065 barcodes pass that limit; 71 of them have fewer than 2 ampR UMIs and were not analysed.
- **Sample 2b** is named "Regulated", condition "Untreated (Regulated)", in the xlsx. It was "Reg-Arrest 1", natural starvation, and the Notes sheet still uses that name.
- **The Methods do not match the table.** They describe one procedure for all samples (one threshold per condition, 1,000 random barcodes, top 2,000 genes by Fano factor). That holds only approximately for 13a/15a and 13b/15b. The VapC samples use the top 900 cells and 1,800 genes, 2b uses all cells, Exponential 1 was preselected on ampR, Dis-Arrest 1A–3 have a different limit per sample, counted on protein-coding genes, and the McNulty genes were selected by expression, not Fano factor.
- **Strains.** Dis-Arrest 1A–3 are listed as KLYR, following the Methods. Exponential 1 is listed as MG1655 with the S*GFP plasmid, because of its lacI and ampR counts. Please confirm.
- **Very low counts.** Because the limits include 16S rRNA, some Reg-Arrest 2A and 2B cells have only 1 UMI in the analysed matrix.
- **Detected entries** differ from `fraction_non-zero` in `data_metrics.csv` by at most 0.04 percentage points in six matrices. The table uses the values computed from the matrices.
- **PETRI-seq UMIs** are sums over the analysed genes (median 334, 297.5, 232, 10, 23). The response to 2.4 quotes all coding genes (340, 303, 235, 11, 24).
- The older table in `reviewer5_responses.docx` has the uncorrected Exponential 1 values (GMP-Cor 32.7, 113 UMIs, 41 genes; now 24.8, 62, 38).
