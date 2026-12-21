# Reviewer #5, comment 2.4a: response draft (PETRI-seq)

Draft of 2026-12-17. It uses a small set of examples, one figure and one table:
- Figure: `results/petri_seq/figures/petri_seq_rebuttal_figure_20261217_153814.{svg,png}`
- Table: `results/petri_seq/raw/petri_seq_rebuttal_figure_20261217_153814.csv`
- Script: `scripts/petri_seq_rebuttal_figure.py`
- Matrices used (cells × genes, for reproducibility): `petri-seq_data/` (see its README)

The full exploration of the PETRI-seq data is logged in `documents/second_revision/analyses/petri_seq_gmp_cor.md`.

---

## Reviewer comment

> *[Paste the verbatim text of comment 2.4a here. It is not in this repository. Our summary in `rebuttal2_response_suggestions.md`: the reviewer notes that the Ma et al. (BacDrop) datasets are also 10x-based, and asks whether GMP-Cor applies to bacterial scRNA-seq from a platform other than droplets.]*

## Response

We thank the reviewer for this point. The reviewer is correct that BacDrop (Ma et al.), like ProBac-seq, uses the 10x Genomics droplet platform. The two differ in chemistry (random-primed capture versus targeted probes) but not in platform. We have corrected this statement in the text.

To test GMP-Cor on a platform that does not use droplets, we analysed PETRI-seq data from Blattman et al. (*Nature* 2024; GEO GSE229435). PETRI-seq is a split-pool combinatorial-indexing method. Cells are fixed and barcoded in situ over three rounds of plate-based indexing, transcripts are captured with random primers, and rRNA is removed afterwards with Cas9. It therefore differs from ProBac-seq in cell partitioning, barcoding and RNA capture. The study contains many populations; we selected wild-type *E. coli* MG1655 populations that match the conditions in our manuscript.

To make the two platforms directly comparable, we analysed all datasets at the matrix size used throughout the manuscript, about 1,000 cells × 2,000 genes:
- **ProBac-seq:** the published exponential matrix of Fig. 2 (McNulty et al.), unchanged: 998 cells × 2,007 genes.
- **PETRI-seq, cells:** the 1,000 cells with the most total UMIs, with rRNA included. This is how we select cells in our own data, where the ranking includes 16S.
- **PETRI-seq, genes:** rRNA and non-coding features were removed. The 2,000 most highly expressed protein-coding genes were kept; ties at the cut-off left 1,952–1,971 genes in the exponential samples.
- **GMP-Cor:** computed as in the manuscript, by comparing the correlation eigenvalues with those of the column-scrambled matrix.

Equal numbers of cells and genes matter here, because GMP-Cor depends on both. The results are shown in the new Supplementary Fig. SX.

**1. GMP-Cor detects reproducible correlation structure in PETRI-seq data (Fig. SXA).**
We analysed three independent wild-type cultures, each diluted from an overnight culture and sequenced 1 h later. They were grown and sequenced on different days (2022-03-31, 2022-05-27 and 2023-10-16).
- In each culture, 16–18 eigenvalues exceed the largest scrambled eigenvalue.
- GMP-Cor is 8.1, 6.2 and 5.4 (ranges over 10 independent scrambles: 7.8–8.8, 4.9–6.8 and 3.8–5.9).
- Most of these correlation modes are shared by 24–164 of the 1,000 cells, so they are population-wide patterns.

**2. At matched depth and matrix size, PETRI-seq gives lower GMP-Cor than ProBac-seq (Fig. SXB, D).**
The ProBac-seq exponential dataset gives GMP-Cor 13.9 (12.9–14.6), about 1.7–2.6 times the PETRI-seq values. Its leading mode is shared by 364 cells.

The difference is not explained by sequencing depth:
- Median mRNA UMIs per cell are similar: 235–340 in PETRI-seq against 347 in ProBac-seq.
- So is the fraction of non-zero matrix entries: 7.5–10.3% against 10.5%.
- It is also not driven by a few outlier cells. In two PETRI-seq cultures, and in the ProBac-seq dataset, one or a few modes are carried by fewer than 20 cells. Counting only the modes shared by at least 20 cells gives 4.2–6.2 for PETRI-seq against 10.9 for ProBac-seq.

Two technical differences may contribute:
- Random-primed whole-transcriptome capture spreads reads over all genes, while ProBac-seq targets defined genes with probes.
- The PETRI-seq cells were sampled 1 h after dilution from stationary phase, during the transition to exponential growth. The ProBac-seq cells were in balanced exponential growth.

We therefore do not compare absolute GMP-Cor values across platforms. Comparisons between conditions should be made within one platform, as we do throughout the manuscript.

**3. Stationary-phase PETRI-seq data have too few mRNA counts for a reliable estimate (Fig. SXC).**
We also analysed two stationary-phase wild-type populations: the overnight culture from which culture 1 was diluted, and a bioreactor culture after it had reached stationary phase.
- In these cells, 95–97% of the reads are rRNA. The 1,000 selected cells have a median of only 11 and 24 mRNA UMIs, and only 0.7–1.4% of the matrix entries are non-zero.
- Of the selected genes, 98% are detected in fewer than 5% of cells, and 318–766 are detected in 3 or fewer cells.
- GMP-Cor is 0 in both: no eigenvalue exceeds the scrambled maximum.
- At these counts the spectrum is dominated by sampling noise. A value of 0 therefore cannot distinguish weak correlation from insufficient signal, and we do not interpret these values biologically.

These populations are sparser than any dataset in our study; our sparsest ProBac-seq datasets have 32–59 mRNA UMIs per cell (1.9–3.6% non-zero). We now state in the Discussion that GMP-Cor requires sufficient mRNA counts per cell, and that per-cell counts should be checked before GMP-Cor values from different conditions are compared.

**Summary.**
- GMP-Cor applies to bacterial scRNA-seq from a split-pool, random-primed platform generated in another laboratory.
- It detects correlation structure that is reproducible across independent exponential cultures.
- At matched depth and matrix size, the values are lower than in our ProBac-seq data, so absolute values should be compared within a platform.
- Like any correlation measure, it needs enough mRNA per cell, which stationary-phase PETRI-seq data do not provide.

We added this analysis to the Supplementary Information as Supplementary Note SX and Fig. SX, with a sentence in the Results and the Discussion.

## Proposed manuscript text

**Results (after the sentence on Fig. 2E–G):**

> To test whether the correlation signal depends on the single-cell platform, we analysed PETRI-seq data, a split-pool, random-primed method (Blattman et al. 2024). Three independent exponential cultures showed reproducible correlation signal above the scrambled null (GMP-Cor 5.4–8.1; Supplementary Fig. SX). At the same matrix size and similar depth, these values were lower than in ProBac-seq exponential data (13.9), indicating that absolute GMP-Cor values should be compared within a platform.

**Discussion (limitations):**

> GMP-Cor requires sufficient mRNA counts per cell. In stationary-phase PETRI-seq data, with a median of 11–24 mRNA UMIs per cell, the correlation spectrum could not be distinguished from the scrambled null (Supplementary Fig. SX), so per-cell counts should be checked before comparing conditions.

**Supplementary Fig. SX legend (draft):**

> GMP-Cor on PETRI-seq data (Blattman et al. 2024) and ProBac-seq data analysed with the same pipeline. All matrices are about 1,000 cells × 2,000 genes. (A–C) Complementary cumulative distribution of correlation eigenvalues: grey, below the largest scrambled eigenvalue; blue, above it; black, scrambled data; dashed line, largest scrambled eigenvalue. (A) PETRI-seq, three independent wild-type cultures 1 h after dilution from overnight. (B) ProBac-seq, exponential wild-type cells (McNulty et al.). (C) PETRI-seq, wild-type stationary phase. (D) GMP-Cor; bars, one scramble; dots, 10 independent scrambles. (E) Cell and gene statistics. PETRI-seq: the top 1,000 cells by total UMIs (rRNA included) and the 2,000 most highly expressed protein-coding genes. ProBac-seq: the published matrix of Fig. 2.

---

## Notes for the authors (not for the reviewer)

**Before sending:**
- **Permutation p-values.** The main text quotes p-values from 2,000 scrambles; here only 10 scrambles per dataset were run. Either run the permutation test on these seven datasets, or describe the evidence as "positive in all 10 scrambles".
- **ProBac-seq comparison: `adam_matrix_filtered2` only**, the single McNulty et al. exponential sample, as published (998 × 2,007). `adam_matrix_filtered` (1,994 × 3,973) is not used.
  - Our own exponential dataset, `Expira_biorep_t0A` (Fig. 2E, "Exponential 1"), is **not** included. Its published GMP-Cor comes from modes carried by about 1 cell each.
  - Under the mean-expression gene rule it gives about 0 (memory note, `scripts/expira_gene_filter.py`).
  - If the reviewer or editor asks why Fig. 2E's dataset is absent, we need an answer. This is a separate issue for the manuscript.
- **Check the McNulty description.** The draft calls the McNulty matrices "our ProBac-seq exponential datasets". Confirm that this wording fits how the manuscript credits them.
- **Gene selection differs between the platforms.** The ProBac-seq matrix keeps its published panel (dispersion-selected); PETRI-seq uses the top 2,000 genes by mean. Selecting 2,000 of `adam_matrix_filtered2`'s 2,007 genes by mean would give essentially the same matrix, so the comparison is not sensitive to this. Mean selection was needed for PETRI-seq because dispersion selection picks hundreds of genes detected in ≤3 cells, which produce 1–4-cell modes. The Supplementary Note should say this.
- **No ≥5% detection filter is applied to any dataset in the figure.** About half of every panel is genes detected in <5% of cells, ProBac-seq included (1,061 of 2,007). In the stationary panels that is 98% (1,436 and 1,719 genes), and applying the filter would leave only 27 and 78 genes.
- **Matrix size.** The earlier 800 × 1,600 runs came from the old notebook's settings. Going to 1,000 × 2,000 changes the values only slightly (7.7/5.7/5.2 became 8.1/6.2/5.4). The 200 extra, shallower cells do add modes carried by 5–10 cells in cultures 1 and 3 (the top mode in each); those modes contribute 3.1 and 1.2 of their GMP-Cor.

**Comparisons not to overstate:**
- **The stationary example invites a question about Dis-Arrest. Decide whether to include it.**
  - Our Dis-Arrest ProBac-seq matrices are also sparse: 32–59 mRNA UMIs per cell, 1.9–3.6% non-zero (`sample_15a` 32 and 1.9%, GMP-Cor 0).
  - The bioreactor stationary PETRI-seq population (24 and 1.4%) is close to `sample_15a`. If we call 0 "unreliable" there, a reviewer may ask why `sample_15a`'s 0 means dysregulation.
  - Our defence is within-platform: Reg-Arrest matrices at similar sparsity (`sample_13b` 78.5 UMIs and 2.9%; `sample_15b` 93.5 and 4.3%) give 22–32. So ProBac-seq resolves structure at these counts.
  - Even so, depth is not fully matched (Reg 79–94 vs Dis 32–59). The provenance doc's depth analysis is the place to check before sending.
  - The safer option is to drop panel C and point 3, and mention the stationary limitation in one sentence.
- **The cause of the platform gap is not resolved.** Capture chemistry and physiological state (1 h after dilution versus long exponential growth) are confounded. The only steady-exponential PETRI-seq sample, `t1_undil_WT_20210722`, gives 3.2. It is shallower (124 mRNA per cell), so it does not separate the two.
- **Overnight stationary spectrum.** For `WT_stat_20220331`, the empirical spectrum lies *below* the scrambled one near the edge. This is a sparsity effect; do not interpret it.
- **Cell selection changes the PETRI-seq answer.** Ranking cells by mRNA instead of total counts gives 0.3–2.1 for the same 1 h populations. We use total-count ranking because it matches the manuscript (provenance doc, rule 7). Be ready to say so if asked.
- **Left out on purpose:**
  - `tet1hr` and `metG_pre`, whose modes are carried by 1–7 cells.
  - CFT073 and the bioreactor exponential sample, which are shallow and have few-cell top modes.
  - The 2020 PETRI-seq data, which were not rRNA-depleted and were analysed only with mRNA ranking.
  - All are logged in `petri_seq_gmp_cor.md`.

**Sources:**

| Number | Source |
|---|---|
| All GMP-Cor values, modes, cells per mode, depth and non-zero fraction | `results/petri_seq/raw/petri_seq_rebuttal_figure_20261217_153814.csv` and the matching `logs/*.json` |
| rRNA fraction of the selected stationary cells (95–97%) | `median_rrna_frac` in the rebuttal figure CSV (0.973, 0.951) |
| GMP-Cor from modes shared by ≥20 cells | eigenvalues (`raw/*_eigenvalues.npz`) minus `lambda_max_scr`, split by `mode_cell_prs` in the log |
| Depth and sparsity of our arrest datasets | `data_for_paper/*.csv` (median row sum, fraction non-zero); GMP-Cor from `results/data_metrics/data_metrics.csv` |
| Population conditions | GEO GSE229435 sample records; Blattman et al. 2024, Methods |
| Steady-exponential and few-cell-mode populations | `results/petri_seq/raw/petri_seq_summary_figure_priority1_20261216_092127.csv` |
