# Reviewer #5, comment 2.4a: response draft (PETRI-seq)

Draft of 2026-12-16. Built from the runs logged in `documents/petri_seq_gmp_cor.md` (sections "Summary figure of the current variant" and "Priority-1 populations"). Sources for every number are listed at the end.

---

## Reviewer comment

> *[Paste the verbatim text of comment 2.4a here. It is not in this repository. Our summary in `rebuttal2_response_suggestions.md`: the reviewer notes that the Ma et al. (BacDrop) datasets are also 10x-based, and asks whether GMP-Cor applies to bacterial scRNA-seq from a platform other than droplets.]*

## Response

We thank the reviewer for this point. The reviewer is correct that BacDrop (Ma et al.), like ProBac-seq, uses the 10x Genomics droplet platform. The two differ in chemistry (random-primed capture versus targeted probes) but not in platform. We have corrected this statement in the text.

To test GMP-Cor on a platform that does not use droplets, we analysed PETRI-seq data from Blattman et al. (*Nature* 2024; GEO GSE229435). PETRI-seq is a split-pool combinatorial-indexing method. Cells are fixed and barcoded in situ over three rounds of plate-based indexing. Transcripts are captured with random primers rather than probes, and rRNA is removed afterwards with Cas9. It therefore differs from ProBac-seq in cell partitioning, barcoding and RNA capture.

We applied the same pipeline as for our own data:
- **Cells:** cells were ranked by total UMI counts with rRNA included, as we rank our cells with 16S included, and the top 800 cells were kept.
- **Genes:** rRNA and non-coding features were removed. The 1,600 most highly expressed protein-coding genes were kept.
- **GMP-Cor:** computed exactly as in the manuscript, by comparing the eigenvalues of the gene-gene correlation matrix with those of the column-scrambled matrix.

We analysed seven wild-type populations grown in rich defined medium (SM9) at 37 °C:
- **Lag-to-exponential transition:** three independent cultures of *E. coli* MG1655, each diluted from an overnight culture and sampled after 1 h, on different days. A fourth such culture is the 1 h control for the paper's 6-day stationary experiment.
- **Steady exponential growth:** MG1655 sampled directly from a bioreactor after more than 12 h of exponential growth, and 20 min after diluting that culture.
- **A second strain:** the uropathogenic *E. coli* strain CFT073, 1 h after dilution.

The results are shown in the new Supplementary Fig. SX and Supplementary Table SX.

1. **Every population shows correlation structure above the scrambled null.** In all seven, 10–18 eigenvalues exceed the largest scrambled eigenvalue. GMP-Cor is positive for every one of 10 independent scrambles (Supplementary Fig. SXA–B).
2. **The result is reproducible across independent cultures.** The three 1 h cultures from different days give GMP-Cor 7.7, 5.7 and 5.2 over about 1,550–1,600 genes. Each has a leading mode shared by about 90–150 cells, which is a population-wide pattern rather than a few outlier cells.
3. **The magnitude is in the range of our exponential data, at its low end.** Per gene, the three cultures give 3.3–5.0×10⁻³. Our ProBac-seq exponential datasets give 5.3–6.9×10⁻³ with their published gene panels. Depth per cell is similar: a median of 250–360 mRNA UMIs per cell in the PETRI-seq populations against about 280–350 in ours. GMP-Cor also depends on the number of cells and genes, so this comparison is approximate.
4. **Fewer mRNAs per cell generally weaken the signal, as expected.** Across the wild-type populations, GMP-Cor mostly rises with median mRNA per cell:

   | Population | Median mRNA UMIs per cell | GMP-Cor |
   |---|---|---|
   | Bioreactor, steady growth | 124 | 3.2 |
   | CFT073, 1 h | 166 | 2.4 |
   | Bioreactor, 20 min after dilution | 216 | 4.4 |
   | MG1655, 1 h (6-day control) | 224 | 7.7 |
   | MG1655, 1 h (three cultures) | 246–360 | 5.2–7.7 |

   The two shallowest populations are the bioreactor population and CFT073 (125–165 mRNA UMIs per cell; 85% and 78% rRNA). In both, the leading mode is carried by only 9–14 cells, so their values should be read with caution. To flag such cases we report, for every mode, the number of cells that carry it (the participation ratio; Supplementary Table SX). We recommend this check for any new dataset.

One adaptation is needed for random-primed, whole-transcriptome data. Methods that capture the whole transcriptome detect thousands of genes in only a handful of cells. Selecting genes by dispersion, as we do for our probe-based data, picks many of these rarely detected genes. They then produce eigenvalues carried by one to four cells. Selecting genes by mean expression avoids this: no selected gene is detected in 3 or fewer cells, and the median gene is detected in 15–49 of the 800 cells. Probe-based data do not have this problem, because every probe targets a defined gene.

We conclude that GMP-Cor applies to bacterial scRNA-seq data from a split-pool, random-primed platform in a different laboratory. It detects reproducible correlation structure in growing *E. coli*, of a magnitude comparable to our droplet-based exponential data. We have added this analysis to the Supplementary Information (Supplementary Note SX, Fig. SX and Table SX). We also added a sentence to the Results section on exponential growth, and to the Discussion, noting the gene-selection adaptation and the participation-ratio check.

## Proposed manuscript text

**Results (after the sentence on Fig. 2E–G):**

> To test whether the result depends on the single-cell platform, we also analysed PETRI-seq data, a split-pool combinatorial-indexing method with random-primed capture (Blattman et al. 2024). Three independent wild-type *E. coli* cultures, each 1 h after dilution, showed reproducible correlation signal above the scrambled null (GMP-Cor 5.2–7.7; Supplementary Fig. SX).

**Supplementary Note SX: GMP-Cor on PETRI-seq data (outline)**
- **Data:** GSE229435, raw counts from the authors' Seurat object. Table of populations with their conditions.
- **Pipeline:** the steps above, with one sentence on why genes are selected by mean expression.
- **Results:** Fig. SX and Table SX.
- **Caveats:** depth dependence, the few-cell modes in the shallowest populations, and the approximate nature of per-gene comparisons across different numbers of cells and genes.

**Supplementary Fig. SX legend (draft):**

> GMP-Cor on PETRI-seq data (Blattman et al. 2024). (A) Complementary cumulative distribution of correlation eigenvalues for each population: grey, below the largest scrambled eigenvalue; blue, above it; black, scrambled data; dashed line, largest scrambled eigenvalue. (B) GMP-Cor. Bars, scramble 1; dots, 10 independent scrambles; hatched bars, leading mode carried by fewer than 20 cells (participation ratio). (C) Cell and gene statistics. Cells: top 800 by total UMIs (rRNA included); genes: top 1,600 protein-coding genes by mean expression.

---

## Notes for the authors (not for the reviewer)

**Before sending:**
- **Permutation test.** Run the manuscript's permutation test (2,000 scrambles, as in `data_metrics.csv`) on the seven wild-type populations, so we can quote p-values like the main text does. So far only 10 scrambles per population were run.
- **Figure.** Make Fig. SX from the wild-type populations only. The current figure (`results/petri_seq/figures/petri_seq_summary_figure_priority1_20261216_092127.*`) also contains `tet1hr` and `metG_pre`. Both are dominated by modes carried by 1–7 cells, which would distract.
- **Gene selection.** Decide whether Methods says "mean expression" for PETRI-seq versus dispersion for our data, or rerun PETRI-seq with dispersion selection plus a detection floor. Next step 2 in `petri_seq_gmp_cor.md` is still open.
- **Cell number.** Our data use about 1,000 cells; this run used 800 (the old notebook setting). Consider rerunning at 1,000 so n matches, or state the difference.

**Comparisons not to overstate:**
- Per gene, PETRI-seq wild type (3.3–5.0×10⁻³) sits **below** our ProBac-seq exponential datasets with their published panels. Those are `adam` 5.3 (21.2 over 3,973 genes) and `adam2` 6.9 (13.8 over 2,007 genes). `Expira_biorep_t0A` gives 16 (32.7 over 1,997 genes), and the Ma et al. datasets 47–60. Per-gene values from different n and p are only indicative. "Comparable, at the low end" is the defensible wording.
- **Do not compare steady growth with 1 h cultures as biology.** The bioreactor population (3.2) is also the shallowest wild-type sample.
- **Cell selection changes the answer.** With cells ranked by mRNA instead of total counts, the same `WT_1hr` populations give 0.3–2.1. The response uses total-count ranking because it matches the manuscript (provenance doc, rule 7). If a reviewer asks, we should say so openly.
- **The 2020 PETRI-seq data (Blattman 2020) are left out.** They were analysed only with mRNA-based selection, and their rRNA was not depleted. Rerun them under total-count ranking before citing them.

**Sources:**

| Number | Source |
|---|---|
| PETRI-seq GMP-Cor, modes, participation ratios, depth | `results/petri_seq/raw/petri_seq_summary_figure_priority1_20261216_092127.csv` and the matching `logs/*.json` |
| Our exponential GMP-Cor | `results/data_metrics/data_metrics.csv` (`sum_denoised_ev`); gene counts from `data_for_paper/*.csv` columns |
| Our exponential depth (about 280–350 UMIs per cell) | `petri_seq_gmp_cor.md`, status summary, item 5 |
| Rarely detected genes under dispersion selection | `petri_seq_gmp_cor.md`, "Diagnostics" |
| Population conditions | GEO GSE229435 sample records; Blattman et al. 2024, Methods |
