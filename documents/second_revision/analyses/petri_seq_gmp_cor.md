# GMP-Cor on PETRI-seq (non-droplet platform) — Reviewer #5, comment 2.4a

**Question.** Does the GMP-Cor pipeline apply to bacterial scRNA-seq data from a non-droplet, split-pool platform?
**Not asked:** whether exponential and stationary cells differ in correlation strength. Depth is deliberately **not matched** between phases, so the two values must not be compared as biology.

## Status summary (2026-12-15) — read this first

The sections below are a chronological log. Several of their conclusions were later corrected. This summary is the current state.

### Datasets

- **PETRI-seq 2020** (Blattman, *Nat. Microbiol.* 2020; GSE141018, Exp. 2.01).
  - Exponential and stationary wild-type cells, operon features.
  - Import: `scripts/petri_seq_import.py` → `data/external/PETRI_seq_GSE141018/`.
- **PETRI-seq 2024** (Blattman, *Nature* 2024; GSE229435). rRNA-depleted, gene features, 61 populations.
  - Raw counts (not downsampled): `rnaseq_correlations/data/tavazoee_2024/GSE229435_seurat_full_with_CFT.rds`, with per-population CSVs alongside. **No download is needed.**
  - Depth per population: `results/petri_seq/raw/petri_seq_2024_population_depth_20261215_165803.csv`.
  - Main populations used:
    - `WT_1hr_20220331` and `WT_1hr_20220527`: wild type 1 h after dilution of an overnight culture. Technical replicates.
    - Also `d1_1hr_1_20220807`, `metG_pre_20231016`, `t1_20min_WT_20210722`, `tet1hr_20230919`.
  - Unusable for GMP-Cor (rRNA 90–100%; hundreds of cells with < 10 mRNA UMIs): stationary, ampicillin and rifampicin populations.

### Current conclusions

1. **Cell selection is the decisive choice, and the manuscript ranks cells by total counts with rRNA/16S included.**
   - `gmp_cor_provenance_analysis.md` rule 7 says not to select on mRNA, because that conditions on the quantity GMP-Cor measures.
   - All the main runs below used mRNA-based selection, so they are **not** manuscript-consistent:
     - `petri_seq_gmp_cor.py` (2020);
     - `petri_seq_2024_gmp_cor.py`;
     - the diagnostics;
     - the overdispersion and top-2000 runs.
2. **Under total-count ranking** (notebook-style pipeline: 800 cells, top 1600 genes by mean, one draw), GMP-Cor is:
   - `WT_1hr_20220331`: 7.7–8.1, about 5×10⁻³ per gene. This is comparable to our exponential datasets with their published panels (5–7×10⁻³).
     - The top mode spans about 55–93 cells, and 17–18 modes cross the threshold.
     - With mRNA ranking: 2.1 and 7 modes.
   - `d1_1hr` 6.7–7.7, `t1_20min` 4.4–5.8, `tet1hr` 8–11, `metG_pre` about 32.
   - `metG_pre`, `tet1hr` and partly `d1_1hr` are inflated by modes carried by 1–13 cells.
3. **Why ranking matters.** In growing PETRI-seq populations, total and mRNA rankings agree as well as or better than in the manuscript data:
   - Spearman 0.76–0.92, against 0.54–0.62;
   - top-1000 overlap 48–87%;
   - mRNA recovery 0.84–0.97.

   Even so, the 13–52% of cells that change identity change GMP-Cor 2–9×. The cells added by total ranking have relatively more rRNA, which plausibly reflects growth-state heterogeneity. This is not yet verified.
4. **The gene panel is not the driver.** Ranking cells by total counts and then dropping non-coding genes gives the same values as the notebook.
5. **Withdrawn claims.** Do not reuse these:
   - "PETRI-seq is too shallow". The manuscript's exponential matrices are equally deep and sparse: about 280–350 UMIs per cell, 5–10% non-zero.
   - "mRNA ranking is the correct analogue of the manuscript."
   - The near-zero GMP-Cor (< 1.5) as the PETRI-seq result. It holds only under mRNA selection.
6. **Findings that still hold, though all were measured on mRNA-selected cells:**
   - With a Fano top-2000 panel, hundreds of genes detected in ≤3 cells produce 1–4-cell modes. A ≥5%-detection gene filter turns these into population-wide modes.
   - PETRI-seq counts are near-Poisson: median depth-corrected Fano 1.02–1.06, against 1.55 in our exponential matrices. This is a symptom rather than a cause, because our Reg datasets 2b and VapC t5B are also about 1.1.
   - `wt_amp_20231016`'s notebook value (about 100) is a single-cell artifact.
   - `metG_amp_20231016` has a population-wide mode (about 330 cells; persister markers *cysK*, *ariR*, *rpoS*, *aceA*) that reflects a mix of persister and non-persister states.
7. **Open questions for our own data:**
   - `sample_15a` (Dis-Arrest) shows the same low-detection-gene signature with its published panel. The Reg/Dis gap survives the ≥5% rule.
   - The adam matrices' overdispersion at very low means (implied CV² of about 15) may be technical.

### Summary figure of the current variant (2026-12-16)

- Figure: `results/petri_seq/figures/petri_seq_summary_figure_20261216_085926.{svg,png}`. Table, eigenvalues and log: same tag in `raw/` and `logs/`. Script: `scripts/petri_seq_summary_figure.py`.
- Variant: A2 of the notebook reproduction. Cells are the top 800 by total UMIs with rRNA included; then rRNA and non-coding features are removed; genes are the top 1600 by mean; old `get_eig_dist`, one scramble per call.
- Panels:
  - A: CCDF of the correlation spectrum in the manuscript format (figure 2 E–G).
  - B: GMP-Cor (scramble seed 0), with 10 scramble seeds as dots. Bars are hatched when the top mode is carried by fewer than 20 cells.
  - C: table of cell and gene statistics.
- Results (seed 0; range over 10 seeds in brackets):

| Population | Median UMI/cell (rRNA %) | Median mRNA/cell | Genes | Non-zero | GMP-Cor | Per gene (×10⁻³) | Top-mode cells |
|---|---|---|---|---|---|---|---|
| `WT_1hr_20220331` | 1107 (68%) | 360 | 1548 | 13.2% | 7.7 (6.9–8.0) | 5.0 | 93 |
| `WT_1hr_20220527` | 1264 (75%) | 322 | 1579 | 12.3% | 5.7 (5.7–7.1) | 3.6 | 150 |
| `d1_1hr_1_20220807` | 876 (76%) | 224 | 1533 | 9.5% | 7.7 (6.7–9.3) | 5.0 | 13 |
| `t1_20min_WT_20210722` | 845 (75%) | 216 | 1561 | 8.8% | 4.4 (3.2–5.7) | 2.8 | 35 |
| `tet1hr_20230919` | 233 (66%) | 81 | 1455 | 4.9% | 8.0 (5.6–11.0) | 5.5 | 1 |
| `metG_pre_20231016` | 1441 (77%) | 362 | 1555 | 13.2% | 32.2 (30.4–33.3) | 20.7 | 7 |

- **New:** the technical replicate `WT_1hr_20220527` gives 5.7 (seed median 6.1) under total-count ranking, with a population-wide top mode (about 150 cells). The two `WT_1hr` replicates agree within the scramble spread.
- `WT_1hr_20220527` has no CSV in `rnaseq_correlations/data/tavazoee_2024`; it is read from the mtx export. Running `WT_1hr_20220331` from its mtx reproduces the CSV result exactly (7.733, 800 cells, 1548 genes).
- No gene in these panels is detected in ≤3 cells: the mean-based gene selection avoids the low-detection modes of the Fano panels.
- Still to do: next step 1 below (the main pipeline with total-count selection and 10 cell draws). This figure uses the notebook-style pipeline, one cell set per population.

### Priority-1 populations (2026-12-16)

- Figure: `results/petri_seq/figures/petri_seq_summary_figure_priority1_20261216_092127.{svg,png}` (same tag in `raw/` and `logs/`). Same pipeline as the summary figure above, 9 populations.
- Exported from the RDS with `Rscript petri_seq_2024_export.R t1_undil_WT_20210722 wt_1hr_20231016 CFT073_1hr_20231016`.
- Conditions (GEO GSE229435 and the paper's Methods; all SM9 medium at 37 °C):
  - `t1_undil_WT_20210722`: wild-type MG1655 taken straight from the bioreactor after more than 12 h of steady exponential growth (sample t1, 2 h after OD600 = 0.1, flow stopped). **The only steady-exponential sample in the paper.**
  - `wt_1hr_20231016`: wild type, overnight culture diluted, 1 h. A third `WT_1hr` day.
  - `CFT073_1hr_20231016`: uropathogenic strain CFT073, overnight diluted, 1 h. Its counts use MG1655 gene names; the paper dropped CFT073-only accessory genes, so only shared genes are present (2,821 coding genes detected vs about 3,500 in MG1655 samples).
- Results (seed 0; range over 10 scramble seeds; cell participation ratio of each mode above threshold):

| Population | Median mRNA/cell (rRNA %) | Non-zero | GMP-Cor | Per gene (×10⁻³) | Cells per mode above threshold |
|---|---|---|---|---|---|
| `t1_undil_WT_20210722` | 124 (85%) | 6.4% | 3.2 (2.3–5.3) | 2.1 | 14, 20, 26, 49–104 |
| `wt_1hr_20231016` | 246 (75%) | 9.3% | 5.2 (2.5–5.6) | 3.3 | 87, 15, 43–132 |
| `CFT073_1hr_20231016` | 166 (78%) | 7.7% | 2.4 (1.6–2.4) | 1.6 | 9, 20, 55–128 |

- **Three `WT_1hr` days:** 7.7, 5.7 and 5.2 (3.3–5.0×10⁻³ per gene). Each has a population-wide top mode (87–150 cells). This is the reproducibility result.
- **Steady exponential growth (`t1_undil_WT`):** 3.2, lower than 1 h after dilution. It is also the shallowest wild-type sample (124 mRNA/cell, 85% rRNA), so the difference is not interpretable without matching depth. Its first two modes span 14 and 20 cells; the rest are population-wide.
- **CFT073:** 2.4, with the top mode on about 9 cells. Lower depth and a smaller gene set; weak evidence either way.
- Across wild-type samples GMP-Cor rises with median mRNA/cell (124 → 3.2; 216–246 → 4.4–5.2; 322–360 → 5.7–7.7, except `d1_1hr` 7.7 at 224). Depth is a likely confound for comparisons between PETRI-seq samples.

### Rebuttal figure (2026-12-17)

- Figure: `results/petri_seq/figures/petri_seq_rebuttal_figure_20261217_153814.{svg,png}`. Script: `scripts/petri_seq_rebuttal_figure.py`. Response draft: `documents/second_revision/responses/reviewer5_comment2_4a_response.md`.
- **Matrix size: about 1000 × 2000, the manuscript size.** The earlier 800 × 1600 was the old notebook's setting, with no principled basis. PETRI-seq uses the top 1000 cells by total UMIs and the top 2000 coding genes by mean; ties leave 1,952–1,971 genes.
- **ProBac-seq comparison:** only `adam_matrix_filtered2`, the single McNulty exponential sample, as published (998 × 2,007).
- **Results:**
  - PETRI-seq `WT_1hr` cultures: 8.1, 6.2 and 5.4 at 235–340 mRNA per cell.
  - ProBac-seq: 13.9 at 347 mRNA per cell.
  - Counting only modes carried by ≥20 cells: PETRI-seq 4.2–6.2, ProBac-seq 10.9.
  - Cultures 1 and 3 now have top modes carried by 5–6 cells; the ProBac-seq matrix has one 2-cell mode.
- **Stationary PETRI-seq:**
  - Both give 0: `WT_stat_20220331` at 11 mRNA per cell and 0.7% non-zero; `t4_undil_WT` at 24 and 1.4%.
  - 98% of their genes are detected in <5% of cells. A ≥5% filter would leave 27 and 78 genes.
  - No detection filter is applied to any dataset in this figure.
  - Our Dis-Arrest matrices are 32–59 mRNA per cell and 1.9–3.6% non-zero; see the response draft's notes.
- **Matrices for reproducibility:** `petri-seq_data/` holds the exact six matrices used (cells × genes, integer UMIs), with a README and `datasets.csv`. Each file was re-read and reproduces the figure's GMP-Cor exactly. Regenerate with `python petri_seq_rebuttal_figure.py --export <figure csv>`.

### Next steps

1. **Rerun the main pipeline with total-count cell selection** (rRNA included in the ranking, then dropped): 1000 cells, manuscript gene selection, 10 draws.
   - Populations: `WT_1hr_20220331`, `WT_1hr_20220527`, plus `d1_1hr` and `t1_20min`.
   - Report the cell participation ratio of the modes above threshold, to separate population structure from few-cell modes.
   - Simplest route: add a `cell_ranking={"total","mrna"}` option to `scripts/petri_seq_2024_gmp_cor.py`. Its `build()` currently thresholds on mRNA.
2. Decide which gene selection matches the manuscript: Fano top-2000, or the manuscript's `filter_by_gene_dispersion(min_dispersion=1)`, and whether to add a detection floor.
3. Optionally, test balanced growth: the bioreactor's undiluted wild-type population `t1_undil_WT_20210722` (8,751 barcodes; top-1000 median mRNA 143).
4. Then rewrite the "Conclusion for the response" for Reviewer #5 2.4a.

### Scripts (all in `scripts/`; outputs in `results/petri_seq/{figures,raw,logs}/`)

| Script | What it does |
|---|---|
| `petri_seq_import.py`, `petri_seq_gmp_cor.py` | 2020 import and GMP-Cor (mRNA selection) |
| `petri_seq_2024_export.R`, `petri_seq_2024_gmp_cor.py` | 2024 export from the RDS and GMP-Cor (mRNA selection) |
| `petri_seq_vs_manuscript_diagnostics.py` | Code-path control; gene-detection structure; shared-gene and ≥5%-detection panels |
| `petri_seq_overdispersion.py` | Depth-corrected Fano factors, PETRI-seq vs manuscript |
| `petri_seq_top2000_fullpanel.py` | Top 2000 cells (by mRNA) × all detected features |
| `petri_seq_notebook_reproduction.py` | Reproduces `rnaseq_correlations/scripts/tavazoee_2024_data.ipynb`. Variants: A notebook, A2 total-ranked then biotype filter, B mRNA-ranked, C current `get_eig_dist` |
| `petri_seq_summary_figure.py` | Summary figure of variant A2 (total-count ranking): CCDF spectra, GMP-Cor, cell and gene table |
| `petri_seq_rebuttal_figure.py` | Rebuttal figure: PETRI-seq exponential ×3, ProBac-seq exponential through the same pipeline, PETRI-seq stationary ×2 |
| `petri_seq_rrna_ranking_check.py` | Total vs mRNA cell ranking metrics for PETRI-seq (manuscript side: provenance doc §9) |

## Data

- **Source:** PETRI-seq Experiment 2.01 (Blattman et al., *Nat. Microbiol.* 2020; GEO GSE141018 / GSM4489500). *E. coli* MG1655 wild type.
- **Phases:** exponential (OD600 0.4) and early-stationary (OD600 3.87) cells, grown and fixed separately. Each phase has its own round-1 (RT) barcodes, so labels are assigned experimentally, not inferred.
- **Features:** operons, not genes. Matrix: 41,217 barcodes × 7,888 features covering both species, sense and antisense.
- **Import:** `scripts/petri_seq_import.py` → `data/external/PETRI_seq_GSE141018/processed/`.
- **Check against the paper:** the import reproduces the published cell numbers and depth.

  | | Exponential | Stationary | Paper (exp / stat) |
  |---|---|---|---|
  | Cells | 3,560 | 4,630 | 3,547 / 4,627 |
  | Median mRNA UMIs per cell | 226 | 27 | 227 / 27 |

## Pipeline (manuscript Methods, applied per phase)

Script: `scripts/petri_seq_gmp_cor.py`.

1. **Features.** Keep *E. coli* sense operons. Drop the lumped `rRNA` feature (the analogue of the omitted 16S probe), all antisense features and all *S. aureus* features. The strain is wild type, so there are no plasmid genes.
2. **Cells.**
   - Start from PETRI-seq's own cell call: ≥90% of UMIs from *E. coli* and >128 total UMIs (Blattman ED Fig. 6h), plus ≥15 mRNA UMIs (their PCA filter).
   - Then, as in the manuscript, set a lower **mRNA** UMI threshold so that about 1000 cells pass: the highest integer threshold that leaves ≥1000 cells.
   - The threshold is set separately per phase, because each phase is its own condition with one dataset.
   - The threshold is on mRNA rather than total counts because rRNA is 68–83% of total UMIs (see the provenance note on 16S).
   - Result: **≥309 mRNA UMIs (exponential, 1,006 cells)** and **≥44 mRNA UMIs (stationary, 1,040 cells)**.
3. **Operon selection.** Top 2000 operons by Fano factor over the phase's thresholded pool (`AnnMat.filter_by_gene_dispersion(target_number=2000)`).
4. **Cell draws.** 10 random 1000-cell draws (seeds 0–9), all using the same 2000 operons. The pools are only slightly larger than 1000 cells, so the draws differ by at most 6 (exponential) or 40 (stationary) cells. Most of the spread between draws therefore comes from scramble noise in the threshold, not from which cells are drawn.
5. **GMP-Cor.** `af.get_eig_dist(norm=True, norm_method='sum', norm_sum=1)`. The threshold is the mean of 10 scrambles.
6. **Omitted:** the B = 2000 permutation test, for runtime. There are no p-values or CIs.

## Results

Main run: `results/petri_seq/raw/petri_seq_2.01_gmp_cor_mrna1000_20261215_152349_draws.csv`.

| | Exponential | Stationary |
|---|---|---|
| mRNA UMI threshold (cells passing) | ≥309 (1,006 of 3,560) | ≥44 (1,040 of 4,630) |
| Median mRNA UMIs per cell (pool) | 382 | 54 |
| Median UMIs per cell within the 2000-operon panel | 369 | 50 |
| Fraction of non-zero entries (1000 × 2000) | 7.1% | 2.3% |
| p_kept | 1996–2000 | 1981–1995 |
| Operons detected in only one cell of the draw | 147–156 | 313–325 |
| λ_max^scr (median) | 6.12 | 6.41 |
| λ_max (median) | 6.33 | 7.25 |
| Modes above threshold | 1–4 | 1 |
| **GMP-Cor median (range)** | **0.26 (0.12–0.73)** | **0.84 (0.61–1.94)** |
| Cell participation ratio of the top mode | 2.6–2.7 | 1.02–1.04 |

**Stationary.** The single mode above threshold is the same single cell in every draw (participation ratio 1.04).

**Exponential.**
- The top mode (λ ≈ 6.33) is carried by 2–3 cells.
- In some draws a second mode just above threshold is spread wider: participation ratio 12–24, and 110 in one draw.
- These modes exceed the threshold by only 0.1–0.4, which is within the scramble noise.

**Earlier variant (superseded).** With the PETRI-seq cell call only (≥15 mRNA UMIs; pools of 3,560 and 4,630 cells), results were:
- GMP-Cor 0.88 (0–2.25) for exponential and 0.18 (0–5.26) for stationary.
- Modes were again carried by 1–14 cells.
- Outputs: `…_gmp_cor_20261215_151732*`. To reproduce, set `mrna_threshold_target_cells` above the pool size.

For comparison, GMP-Cor in the manuscript datasets (`results/data_metrics/data_metrics.csv`):
- Dis-type datasets: 0–9.6.
- Reg-type ProBac-seq and VapC datasets: 13–38.
- `deb_*` external datasets: 129–137.

Their fraction of non-zero entries is 1.0–12.5%, so the PETRI-seq sparsity alone is within the range the method has handled before.

![](../results/petri_seq/figures/petri_seq_2.01_gmp_cor_mrna1000_20261215_152349.png)

## Interpretation

**The pipeline runs, but the spectra are indistinguishable from scrambled.** Both phases give a spectrum that lies on the scrambled spectrum up to the edge. Very few eigenvalues cross λ_max^scr, and only by a small margin. GMP-Cor is at or below the smallest Dis-type values in the manuscript.

**The few modes above threshold are not population-level correlations.** The cell participation ratio of a mode is about the number of cells that carry it.
- *Stationary:* the one mode above threshold is a single cell.
  - Its top-loading operons are detected in that cell only.
  - After z-scoring, k operons that co-occur in a single cell form an eigenvalue of about k.
  - In the earlier variant, the same mechanism gave a single-cell outlier at λ₁ = 11.1 (GMP-Cor 5.3).
- *Exponential:* the top mode is 2–3 cells. Any wider modes sit within scramble noise of the threshold.

**Why there is no signal: depth.** The 2000-operon panel covers almost the whole detected transcriptome: 2,476 operons in exponential cells and 2,364 in stationary cells. Even after restricting to the deepest ~1000 cells (median about 50 UMIs per cell in stationary, about 370 in exponential), most operons are 0 or 1 in every cell. The selected set still includes 150–325 operons seen in only one cell of the draw, so the Fano ranking mostly picks up sampling noise rather than variable genes.
- The manuscript's probe panel concentrates counts on fewer genes.
- In PETRI-seq, counts are spread over the whole transcriptome at roughly 2.5–10% capture.

## Conclusion for the response

> **Superseded (2026-12-15).** The depth argument below does not hold: the manuscript's exponential datasets have comparable per-cell depth (about 280–350 UMIs) and sparsity. See the 2024 section, "Diagnostics".

- **The method transfers mechanically to PETRI-seq.** The pipeline runs unchanged on operon counts from a split-pool, random-hexamer platform. It returns a well-defined scrambled threshold near the Marchenko–Pastur edge for α ≈ 2.
- **At this depth it detects no population-level correlation structure.**
  - Even the deepest ~1000 exponential cells (about 380 mRNA UMIs per cell, spread over about 2,400 operons) give GMP-Cor of about 0.3. This is far below every Reg-type manuscript dataset (13–38).
  - The few modes above threshold are carried by one to a few cells.
  - The result does not depend on the cell threshold: the PETRI-seq cell call alone gives the same picture.
- **This is a statement about sensitivity limits, not biology:**
  - Applying GMP-Cor needs enough counts per cell within the analysed panel.
  - PETRI-seq at 2020 capture rates falls below that for a 2000-feature panel.
- **The exponential vs stationary difference must not be interpreted.** Stationary cells have about 8× fewer UMIs and about 3× sparser matrices.

## Caveats

- **Depth is not matched** (by design). See above.
- **No permutation test**, so there are no p-values or CIs.
- **Threshold noise.** The `get_eig_dist` scramble uses the unseeded global RNG, so individual GMP-Cor values change slightly between reruns. With pools of about 1000 cells, this noise is most of the spread across the 10 draws. The operon selection and the conclusion are stable.
- **p_kept.** Operons absent from a draw are dropped by `get_eig_dist`. With the mRNA threshold, p_kept is 1,981–2,000 (α ≈ 2); in the earlier variant it was 1,540–1,818.
- **The figure's third panel says "10 random cell draws".** With pools of about 1000 cells these draws are nearly identical, so the scatter shows scramble noise.
- **Features differ.** Operons rather than genes, and random-hexamer capture rather than targeted probes.
- **Possible follow-up.** A panel sized to PETRI-seq depth, for example the top few hundred operons by mean expression, would test whether any structure is detectable at all. It would no longer be "as in the paper", and GMP-Cor scales with p, so the values would not be comparable to the manuscript's.

## Replication on rRNA-depleted PETRI-seq (Blattman et al., *Nature* 2024)

**Why.** The 2024 protocol depletes rRNA with Cas9 and sequences 2,000–30,000 cells per population, so the deepest 1000 cells can be taken from a much larger pool. A technical replicate is available.

### Data

- **Source:** GEO GSE229435, `GSE229435_seurat_full_with_CFT.rds`. These are raw counts, not the authors' 38-UMI downsampled object.
  - The file was already on disk: `rnaseq_correlations/data/tavazoee_2024/`. No new download was needed.
  - Population label: `cell.type`.
- **Features:** 5,395 genes plus one lumped `rRNA` feature. These are genes, not operons as in the 2020 matrix.
- **Populations:** wild-type MG1655, overnight culture diluted into fresh medium for 1 h (early exponential; part of the paper's growth atlas, Fig. 1e).
  - `WT_1hr_20220331`: 10,806 barcodes.
  - `WT_1hr_20220527`: 5,307 barcodes. A technical replicate of the first.
- **Depth of all 61 populations:** `results/petri_seq/raw/petri_seq_2024_population_depth_20261215_165803.csv`.
  - The deepest populations reach only about 360–460 median mRNA UMIs in their top 1000 cells. This is similar to the 2020 exponential pool (382).
  - Undiluted stationary, ampicillin and rifampicin populations have a median below 30 even in their top 1000 cells (rRNA is 90–100% of their UMIs). They cannot be used.

### Pipeline

Script: `scripts/petri_seq_2024_gmp_cor.py`, with export by `scripts/petri_seq_2024_export.R`.

The pipeline is the same as the 2020 run; the GMP-Cor, draw, plotting and localisation functions are imported from `petri_seq_gmp_cor.py`. It differs only in the cell call:
- Keep barcodes with 9 < mRNA UMIs < 1000, the authors' 2024 barcode filter.
- Then apply the highest mRNA threshold that leaves ≥1000 cells.

### Results

Main run: `results/petri_seq/raw/petri_seq_2024_wt1hr_gmp_cor_20261215_170416_draws.csv`.

| | WT_1hr_20220331 | WT_1hr_20220527 |
|---|---|---|
| mRNA UMI threshold (pool) | ≥302 (1,003 of 10,708) | ≥246 (1,003 of 5,287) |
| Median mRNA UMIs per cell (pool) | 361 | 308 |
| rRNA fraction of UMIs (pool) | 63% | 73% |
| Genes detected in pool | 3,833 | 3,907 |
| Genes selected (p_kept) | 1,995 (1,992–1,995) | 1,948 (1,944–1,948) |
| Fraction of non-zero entries | 9.9% | 8.7% |
| Genes seen in only one cell of the draw | 340–344 | 366–372 |
| λ_max (median) / λ_max^scr (median) | 6.59 / 6.25 | 6.55 / 6.31 |
| Modes above threshold | 1–5 | 0–3 |
| **GMP-Cor median (range)** | **0.51 (0.01–1.36)** | **0.32 (0–0.67)** |
| Top-mode cell participation ratio | 3.4–4.0 | 1.9 |

- The two replicates share 1,179 of their top-2000 genes.
- For comparison, the 2020 exponential run gave 0.26 (0.12–0.73).

![](../results/petri_seq/figures/petri_seq_2024_wt1hr_gmp_cor_20261215_170416.png)

### Interpretation (revised after the depth check)

- **Same result as 2020 with the as-run panel.** The spectrum lies on the scrambled spectrum up to the edge. GMP-Cor is below 1.5 in every draw of both replicates. The top mode is carried by 2–4 cells whose top-loading genes are seen in only 1–2 cells.
- **Depth does not explain it.** The manuscript's exponential datasets have the same per-cell depth and sparsity:

  | | Median UMIs per cell | Non-zero | GMP-Cor (published) |
  |---|---|---|---|
  | `adam_matrix_filtered2` (exponential) | 347 | 10.5% | 13.9 |
  | `adam_matrix_filtered` (exponential) | 282 | 4.7% | 21.1 |
  | PETRI-seq `WT_1hr_20220331` (panel) | 336 | 9.9% | 0.5 |

  The depth argument used for the 2020 run is withdrawn as well. The 2020 exponential pool (382 mRNA UMIs per cell) is also in this range.

### Diagnostics: what separates PETRI-seq from our exponential data

Script: `scripts/petri_seq_vs_manuscript_diagnostics.py`. Output: `results/petri_seq/raw/petri_seq_vs_manuscript_diagnostics_20261215_171644_summary.csv` (per-draw values in `_rows.csv`).

1. **Code path.** The PETRI-seq functions reproduce the published values on the manuscript matrices: adam2 14.0, 15b 28–30, VapC t5B 29–30, 15a 0. The difference is not in the code.
2. **Gene panel composition.** This is the main difference.
   - The Fano top-2000 in PETRI-seq includes about 500–750 genes detected in ≤3 cells of the pool. The manuscript's Reg-type and exponential matrices have 0–83 such genes.
   - Random-hexamer capture detects about 3,800 genes, and the Fano ranking favours rarely-seen genes. Their single-cell co-occurrence produces the 1–4-cell modes.
3. **Restricting PETRI-seq to well-detected genes reveals real, reproducible structure.**

   | PETRI-seq panel (10 draws) | Genes | GMP-Cor median (range) | Modes above | Cells carrying the top mode |
   |---|---|---|---|---|
   | Fano top-2000 (as run), 20220331 | 1,995 | 0.63 (0.31–1.11) | 3–4 | 4 |
   | Genes shared with adam2's panel, 20220331 | 1,755 | 3.05 (2.69–3.37) | about 9 | 3 (a wider mode with about 130 cells is above threshold) |
   | Genes detected in ≥5% of cells, 20220331 | 899 | 2.81 (2.66–2.97) | 7 | 328 |
   | Genes detected in ≥5% of cells, 20220527 | 839 | 2.52 (2.36–2.63) | 6 | 277 |

   With the ≥5% rule the leading modes are population-wide, stable across draws, and present in both technical replicates.
4. **The same rule applied to the manuscript matrices** (genes detected in ≥5% of cells):

   | Dataset | Genes | GMP-Cor | GMP-Cor per gene (×10⁻³) |
   |---|---|---|---|
   | `VapC_biorep_t5B` (Reg) | 1,310 | 28.0 | 21 |
   | `sample_15b` (Reg-Arrest) | 625 | 19.4 | 31 |
   | `adam_matrix_filtered2` (exponential) | 946 | 11.2 | 12 |
   | `adam_matrix_filtered` (exponential) | 765 | 8.6 | 11 |
   | PETRI-seq WT_1hr (2 replicates) | 839–899 | 2.5–2.8 | 3.0–3.1 |
   | `sample_15a` (Dis-Arrest) | 150 | 0.5 | 3.5 |

   - Under a matched rule, PETRI-seq exponential cells show about a quarter of the per-gene correlation of our exponential datasets. This is about the level of Dis-Arrest.
   - Reg-Arrest and Dis-Arrest stay about 9× apart per gene under the matched rule.
   - GMP-Cor scales with p, so per-gene values are the fairer comparison. Even so, p differs (150–1,310), so this is indicative only.

### Overdispersion (Fano factor)

Script: `scripts/petri_seq_overdispersion.py`. Outputs: `results/petri_seq/{raw,figures,logs}/petri_seq_overdispersion_20261215_172640*`.

**What is measured.** Per gene, on the 1000-cell matrices given to GMP-Cor (seed-0 draw; manuscript matrices as published):
- the raw Fano factor;
- a depth-corrected Fano factor: variance divided by the Poisson variance expected given each cell's total counts. A value of 1 means pure sampling noise.

| Dataset | Median raw Fano | Median depth-corrected Fano | Genes > 1.5 | GMP-Cor |
|---|---|---|---|---|
| PETRI 2020 exponential / stationary | 1.00 / 1.00 | 1.00 / 1.00 | 1% | 0.3 / 0.8 |
| PETRI 2024 WT_1hr (both replicates, either panel) | 1.03–1.08 | 1.02–1.06 | ≤1% | 0.3–2.8 |
| `adam_matrix_filtered2` / `adam_matrix_filtered` (exponential) | 1.57 / 1.58 | 1.55 / 1.57 | 60–62% | 14 / 21 |
| `sample_13b` (Reg) | 1.40 | 1.30 | 26% | 22 |
| `sample_15b` (Reg) | 1.27 | 1.12 | 11% | 32 |
| `VapC_biorep_t5B` (Reg) | 1.14 | 1.10 | 2% | 30 |
| `sample_2b` (Reg) | 1.14 | 1.08 | 5% | 38 |
| `SHX_biorep4A` (Dis) | 1.11 | 1.10 | 4% | 3.0 |
| `sample_13a` (Dis) | 1.27 | 1.16 | 15% | 2.5 |
| `sample_15a` (Dis) | 1.00 | 0.98 | 2% | 0 |

**Results.**
- **PETRI-seq 2024 is almost Poisson, like 2020.** The median depth-corrected Fano is 1.02–1.06, with fewer than 1% of genes above 1.5. This holds whether we use the as-run panel or only well-detected genes.
- **This clearly separates it from our exponential matrices.** In the adam datasets, 60% of genes exceed 1.5. The excess is in low- and mid-expression genes (mean 0.01–0.3 counts per cell, Fano 1.5–1.6). PETRI-seq has Fano about 1.05 in the same range.
- **Median overdispersion does not predict GMP-Cor across our own data.**
  - `sample_2b` (1.08) and `VapC_t5B` (1.10) are nearly as close to Poisson as PETRI-seq, yet have the highest GMP-Cor (30–38).
  - `sample_13a` (Dis, 1.16) is more overdispersed than either, yet has GMP-Cor 2.5.
  - GMP-Cor measures *shared* variation across genes. Strong correlations confined to a few hundred genes can coexist with a near-Poisson median.
- **Range of gene means.** The PETRI-seq panel genes sit at higher means (about 0.1–5 counts per cell) than most probe-panel genes (about 0.01–0.3). Only around 0.03–0.3 counts per cell do the ranges overlap enough to compare.

**Conclusion.** Lack of overdispersion is a consistent feature of PETRI-seq (2020 and 2024) and fits its low GMP-Cor. It also matches the gap to our exponential data. But it is not a sufficient explanation, because several of our high-GMP-Cor Reg datasets are equally close to Poisson. Lack of overdispersion is therefore a symptom of weak co-variation, not a separate cause.

**Open question.** In the adam matrices, a depth-corrected Fano of about 1.5 at means of about 0.03 counts per cell implies a cell-to-cell CV² of about 15, which is very large. It is worth checking whether this is biological burstiness or a technical effect, for example repeated UMIs per molecule or probe-specific efficiency. If technical, it would inflate the manuscript's exponential GMP-Cor rather than reveal a PETRI-seq deficit.

### Top 2000 cells, full feature panel

Script: `scripts/petri_seq_top2000_fullpanel.py`. Outputs: `results/petri_seq/{figures,raw,logs}/petri_seq_top2000_fullpanel_20261215_173129*`.

**What changed from the main pipeline.**
- **Cells:** the 2000 cells with the most mRNA UMIs after each population's cell call. This set is fixed, so there are no draws.
- **Features:** every feature detected in those cells, with no Fano selection.
- **Repeats:** `get_eig_dist` was run 5 times to show scramble noise.

| | 2020 exponential (operons) | 2020 stationary (operons) | 2024 WT_1hr_20220331 (genes) | 2024 WT_1hr_20220527 (genes) |
|---|---|---|---|---|
| Features (p) | 2,449 | 2,271 | 3,996 | 4,033 |
| mRNA UMIs per cell (minimum / median) | 207 / 309 | 33 / 44 | 245 / 302 | 183 / 246 |
| Non-zero | 5.5% | 1.8% | 4.9% | 4.3% |
| Features in ≤3 cells | 283 | 609 | 654 | 650 |
| λ_max / λ_max^scr (median) | 4.84 / 4.64 | 4.94 / 4.84 | 6.71 / 6.12 | 6.52 / 6.21 |
| Modes above threshold | 2–7 | 1 | 3–6 | 5–7 |
| **GMP-Cor median (range over 5 repeats)** | **0.48 (0.21–1.01)** | **0.10 (0.02–0.23)** | **1.16 (0.46–1.53)** | **0.95 (0.57–1.52)** |
| GMP-Cor per feature (×10⁻³) | 0.19 | 0.04 | 0.29 | 0.24 |
| Cells carrying the leading modes (top 6, participation ratio) | 92, 172, 17, 26, 25, 61 | 1.9, 7, 6, 14, 53, 33 | 40, 19, 252, 39, 80, 46 | 5, 5, 15, 28, 42, 18 |

![](../results/petri_seq/figures/petri_seq_top2000_fullpanel_20261215_173129.png)

**Results.**
- **GMP-Cor stays near zero** in all four populations (0.1–1.2) even with twice the cells and every feature. Per feature this is 0.04–0.29×10⁻³. Our exponential datasets are 5–7×10⁻³ per gene with their published panels and about 12×10⁻³ under the ≥5% detection rule, so the exponential PETRI-seq populations are about 20–40× lower. Per-feature values across such different p are only a rough comparison.
- **The exponential populations now show wider modes,** for example 252 cells (2024, 20220331) and 92–172 cells (2020 exponential). But their eigenvalues exceed the scramble threshold by only about 0.1–0.6, within scramble noise.
- **2020 stationary is a single-cell mode.** This is unchanged from the main run.
- **Interpretation.** Adding cells and features does not reveal hidden structure. The PETRI-seq spectra are, to within scramble noise, the scrambled spectra. This agrees with the near-Poisson Fano factors above.

### Why the earlier notebook gave much higher GMP-Cor

Notebook: `rnaseq_correlations/scripts/tavazoee_2024_data.ipynb`. Reproduction: `scripts/petri_seq_notebook_reproduction.py`, output `results/petri_seq/raw/petri_seq_notebook_reproduction_20261215_175455.csv`.

**State of the saved notebook.**
- The cells were run out of order (execution counts 2, 301, 16, 232, 17, 316).
- The saved final plot is for `wt_amp_20231016`: 795 cells, 678 genes, λ_max = 48.5 against a scrambled edge of about 3.3.
- Its last cell looks up the `rRNA` feature, which `remove_non_protein_coding_genes` would have removed. So that plot was made **without** the biotype filter.

**The notebook pipeline.**
- Uses the old `rnaseq_correlations/src` library.
- Cells: the top 800 by **total** UMIs, with rRNA still in the matrix.
- Genes: the top 1600 by mean expression.
- rRNA is dropped only after that; then the old `get_eig_dist` (one scramble).

Variant A reproduces the plot: 795 cells, 677 genes, λ_max 45.5.

| Population | A: notebook (cells by total UMIs incl. rRNA) | B: biotype filter first (cells by mRNA) | C: B + current `get_eig_dist` | Cells carrying the top mode (A) |
|---|---|---|---|---|
| `wt_amp_20231016` | **110** (302 of 795 cells have 0 mRNA; median 1 mRNA UMI) | 99 | 90 | 1 |
| `metG_pre_20231016` | **31.6** | 3.6 | 3.2 | 7 (next modes 1, 2) |
| `metG_amp_20231016` | **11.4** | 0.9 | 0.3 | **330** |
| `tet1hr_20230919` | **11.3** | 4.2 | 4.3 | 1 (next modes 2, 5) |
| `WT_1hr_20220331` | **8.1** | 2.1 | 2.2 | 55 (next mode 43) |
| `d1_1hr_1_20220807` | 6.7 | 1.4 | 1.5 | 8 |
| `t1_20min_WT_20210722` | 5.8 | 2.2 | 1.6 | 39 |
| `WT_stat_20220331` | 0 | 0 | 0 | 2 |

**What drives the difference.**
- **The library version does not** (B vs C is small).
- **Cell selection does** (A vs B).
  - Ranking cells by total UMIs selects cells rich in rRNA, regardless of mRNA content. This takes in many low-mRNA cells.
  - After per-cell sum normalization, a cell with a handful of mRNA UMIs gets very large values. Genes seen in only a few such cells then form 1–7-cell modes with large eigenvalues.
  - This accounts for `wt_amp` (about 100, median 1 mRNA UMI per cell), `metG_pre` and `tet1hr`. These are artifacts, not correlation structure.

**Two A-only modes are population-wide and may be real.**
- *`metG_amp_20231016`* (metG* survivors after 4 h ampicillin): mode 0 is carried by about 330 cells. It loads on *cysK*, *ariR*, *ymgA*, *rpoS*, *aceA*, *mscS* and *ompC*, which overlap the paper's metG* persister markers (*cysK*, *mdtK*).
  - Ranking by mRNA (B) keeps mainly high-mRNA cells. Persisters have low mRNA, so B loses this axis and GMP-Cor drops to 0.9.
  - This looks like a mixture of persister and non-persister states, the same kind of structure as the subpopulation-mixing scenario (Reviewer #1).
- *`WT_1hr_20220331`*: modes carried by about 40–55 cells, loading on respiration and TCA-cycle genes (*cyoB*, *aceF*, *sdhA*) and *dppA*/*aceB*. Including cells across a wider range of mRNA content brings in this physiological heterogeneity.

**Correction (2026-12-15): ranking cells by total counts is the manuscript's own rule.**
- The manuscript ranked cells by total counts with 16S included (`gmp_cor_provenance_analysis.md` §3, §9).
- Rule 7 of that document says not to select cells on mRNA counts, because that conditions on the quantity GMP-Cor measures.
- So the mRNA-based cell call in `petri_seq_2024_gmp_cor.py` and in the 2020 run is **not** the manuscript-consistent choice. The earlier statement that it was is withdrawn.

**Total vs mRNA ranking in PETRI-seq.** Script: `scripts/petri_seq_rrna_ranking_check.py`, output `results/petri_seq/raw/petri_seq_rrna_ranking_check_20261215_180614.csv`. Ranked over all barcodes, N = 1000; metrics as in provenance §9.3–9.4.

| | Spearman (total vs mRNA) | Top-1000 overlap | mRNA recovery | Cells with < 10 mRNA in top-1000 by total |
|---|---|---|---|---|
| Manuscript SHX samples (provenance §9) | 0.54–0.62 | 49–67% | 0.83–0.91 | — |
| PETRI-seq growing (`WT_1hr`, `d1_1hr`, `metG_pre`, `t1_20min`, `tet1hr`) | 0.76–0.92 | 48–87% | 0.84–0.97 | 0–14 |
| PETRI-seq ampicillin / stationary | 0.37–0.68 | 38–53% | 0.61–0.84 | 324–977 |

In growing PETRI-seq populations, total ranking tracks mRNA at least as closely as in the manuscript data.

**Separating cell ranking from the gene panel.** Variant A2 ranks cells by total counts (rRNA included) as in A, then applies the biotype filter before gene selection. Output: `results/petri_seq/raw/petri_seq_notebook_reproduction_20261215_180656.csv`.

| Population | A (notebook) | A2 (total-ranked, biotype after) | B (mRNA-ranked) | Cells carrying the top mode (A2) |
|---|---|---|---|---|
| `WT_1hr_20220331` | 8.1 | 7.7 | 2.1 | 93 |
| `d1_1hr_1_20220807` | 6.7 | 7.7 | 1.4 | 13 |
| `metG_pre_20231016` | 31.6 | 32.2 | 3.6 | 7 |
| `t1_20min_WT_20210722` | 5.8 | 4.4 | 2.2 | 35 |
| `tet1hr_20230919` | 11.3 | 8.0 | 4.2 | 1 |

**Conclusions.**
- **The gene panel is not the driver; cell ranking is.** A2 ≈ A. Between the two rankings, 13–52% of cells change identity, and GMP-Cor changes 2–9×.
- **Part of the increase is few-cell modes.** `metG_pre` (top modes 7, 1, 2 cells), `tet1hr` (1 cell) and `d1_1hr` (8–13 cells) are not population structure.
- **Part may be real.** In `WT_1hr` the top mode spans 55–93 cells and 17–18 modes cross the threshold (7 with mRNA ranking).
  - Cells added by total ranking have more rRNA relative to mRNA. The rRNA:mRNA ratio tracks growth state (ribosome content), so including them can add genuine physiological heterogeneity.
- **Under the manuscript's own rule, `WT_1hr` gives about 8 over about 1,550 genes (about 5×10⁻³ per gene).** This is comparable to our exponential datasets with their published panels (5–7×10⁻³). The near-zero values in the sections above all used mRNA-based cell selection and should not be used as the manuscript-consistent result.
- **`wt_amp`'s notebook value (about 100) remains a single-cell artifact:** median 1 mRNA UMI per cell, 302 of 795 cells with zero mRNA.
- **The `metG_amp` population-wide mode** (about 330 cells; persister markers *cysK*, *ariR*, *rpoS*, *aceA*) reflects a mix of persister and non-persister states, not coordination within one state.
- **Open.** The main pipeline (1000 cells, dispersion-selected genes, 10 draws) has not yet been rerun with total-count cell selection. The notebook used 800 cells, mean-selected genes and one draw.

### What remains unexplained

The gap between PETRI-seq exponential cells (about 3×10⁻³ per gene) and our exponential cells (about 11–12×10⁻³) is not depth and not singleton genes. Candidates we cannot separate with these data:

- **Physiological state.** `WT_1hr` is 1 h after diluting an overnight culture: the lag-to-exponential transition, not balanced growth. Our exponential cells were grown for about 13 generations.
  - The bioreactor's undiluted early-exponential wild-type population (`t1_undil_WT_20210722`, 8,751 barcodes) is closer to balanced growth.
  - It is shallower: the top 1000 cells have a median of 143 mRNA UMIs.
- **Platform.** In situ random-hexamer RT and whole-transcriptome capture versus targeted probes. This affects per-gene capture efficiency and technical noise.
- **Strain and medium** differences.

Note on `sample_15a` (Dis-Arrest): with its published panel it shows the same signature as PETRI-seq (358 genes in ≤3 cells, a top mode carried by about 2 cells). A reviewer could ask whether the low Dis-Arrest GMP-Cor is partly this panel effect. Under the ≥5% rule, its per-gene value stays about 9× below Reg-Arrest, so the Reg/Dis contrast survives.

### Conclusion for the response (draft, revised)

> **Superseded pending rerun (2026-12-15).** Every value in this draft comes from mRNA-based cell selection. Under the manuscript's total-count rule, `WT_1hr` gives about 8 (about 5×10⁻³ per gene, comparable to our exponential data). See "Why the earlier notebook gave much higher GMP-Cor". Rewrite after rerunning the main pipeline with total-count selection.

- GMP-Cor runs unchanged on split-pool PETRI-seq data from two protocol generations and three libraries.
- **Gene selection needs to be adapted to whole-transcriptome capture.** With a Fano top-2000 panel, hundreds of genes detected in a handful of cells dominate the top modes. Restricting to genes detected in ≥5% of cells (a rule that leaves our own matrices' conclusions intact) recovers reproducible, population-wide correlation modes in both technical replicates.
- At matched depth and gene rule, these exponential PETRI-seq cells are less correlated than our exponential cells. This may reflect their physiological state (1 h after dilution from stationary phase), the platform, or both.
- We should not claim that PETRI-seq "fails for depth reasons". The honest claim is that GMP-Cor detects structure in PETRI-seq once poorly detected genes are excluded, and its magnitude differs from our exponential datasets for reasons not yet resolved.

### Caveats

- **No permutation test.** The scramble threshold is unseeded, so reruns change values by about ±0.3 for the as-run panel and about ±0.1 for the ≥5% panel.
- **The ≥5% rule is ad hoc.** It changes p, and GMP-Cor scales with p. Per-gene values reduce, but do not remove, this dependence.
- **`filter_by_gene_dispersion` selected 1,948 genes**, not 2000, in `WT_1hr_20220527`.
- **Gene-level features** include co-transcribed operon members, which correlate by construction. This affects PETRI-seq and our probe data alike, but to different degrees.

## Files

| What | Path |
|---|---|
| Import script | `scripts/petri_seq_import.py` |
| GMP-Cor runner | `scripts/petri_seq_gmp_cor.py` |
| Downloaded data (gitignored) | `data/external/PETRI_seq_GSE141018/` (matrix, barcode key, bulk counts) |
| Outputs (main) | `results/petri_seq/{figures,raw,logs}/petri_seq_2.01_gmp_cor_mrna1000_20261215_152349*` |
| 2024 export (R) | `scripts/petri_seq_2024_export.R` → `data/external/PETRI_seq_GSE229435/processed/` (gitignored) |
| 2024 GMP-Cor runner | `scripts/petri_seq_2024_gmp_cor.py` |
| 2024 per-population depth | `results/petri_seq/raw/petri_seq_2024_population_depth_20261215_165803.csv` |
| 2024 diagnostics | `scripts/petri_seq_vs_manuscript_diagnostics.py` → `results/petri_seq/{raw,logs}/petri_seq_vs_manuscript_diagnostics_20261215_171644*` |
| Overdispersion | `scripts/petri_seq_overdispersion.py` → `results/petri_seq/{raw,figures,logs}/petri_seq_overdispersion_20261215_172640*` |
| Top 2000 cells, full panel | `scripts/petri_seq_top2000_fullpanel.py` → `results/petri_seq/{figures,raw,logs}/petri_seq_top2000_fullpanel_20261215_173129*` |
| Notebook reproduction | `scripts/petri_seq_notebook_reproduction.py` → `results/petri_seq/{raw,logs}/petri_seq_notebook_reproduction_20261215_175455*` (A, B, C), `..._20261215_180656*` (A, A2, B) |
| Total vs mRNA ranking | `scripts/petri_seq_rrna_ranking_check.py` → `results/petri_seq/{raw,logs}/petri_seq_rrna_ranking_check_20261215_180614*` |
| 2024 outputs | `results/petri_seq/{figures,raw,logs}/petri_seq_2024_wt1hr_gmp_cor_20261215_170416*` |
| Outputs (earlier variant) | `results/petri_seq/{figures,raw,logs}/petri_seq_2.01_gmp_cor_20261215_151732*` |
