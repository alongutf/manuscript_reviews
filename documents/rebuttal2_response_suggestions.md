# Round-2 reviews: summary and suggested responses

Source: `nat_comm_rebuttal2/Response_to_reviewers.docx` (left unchanged).
Prepared 2026-12-13. These are suggestions for the authors, not answer text.

---

## 1. Summary of the reviews

| Reviewer | Overall stance | Workload |
|---|---|---|
| **#3** | Much improved, values GMP-Cor as a method. Still sees a gap between the biological claims (abrupt arrest → regulatory failure → "Dis-Arrest") and the experiments (SHX in a relA/spoT strain, VapC). Offers **Option 1** (new experiments) or **Option 2** (narrow the claims, substantial rewrite) and **prefers Option 2**. Says repeatedly "I am not calling for additional analysis/experiments". | Heavy text revision; several analyses would strengthen it |
| **#4** | Fully satisfied, no further comments. Code looks sufficient. | None |
| **#5** (replaces #1) | Most comments addressed. Wants clarifications on the UMAP clusters, a wider subsampling range, a dataset overview table, a non-10x external dataset, and the cancer dataset removed from the abstract, plus figure fixes. | Moderate, mostly computational |
| **#6** | ECR co-reviewer note only. | None |

**Main message.** The editor will read #3 as the decisive reviewer. #3 has given an explicit route to acceptance (Option 2). The strongest response follows Option 2 fully, so the claims match the data. It then adds a small number of **cheap, targeted analyses**, mostly computational, that answer the concrete technical questions (#3.5, #3.7, #3.8, #5 subsampling and clusters). Taking Option 2 and *also* answering the technical questions with data puts you in a much better position than arguing for the original framing.

### Recurring themes in Reviewer #3
1. **Terminology and novelty**: Reg-/Dis-Arrest versus existing concepts (gradual vs abrupt starvation, regulated vs disrupted states).
2. **Definition of Dis-Arrest**: is it defined by how cells enter arrest, the state after arrest, or both? Intro, Results and Discussion currently disagree.
3. **"Abrupt" is not supported**: median elongation arrest is 40 min (SD 66 min) after SHX. Gervais et al. 2026 report a *gradual* starvation that arrests in about 45 min.
4. **Generality**: both Dis-Arrest inducers (SHX, VapC) hit tRNA and translation. The KLYR (relA/spoT) background may contribute, and there is no WT + SHX control.
5. **Interpreting GMP-Cor**: sparsity, rare subpopulations, dropout vs true absence, and subpopulations with *different wiring* (not only different expression levels).
6. **Bulk vs single cell**: the claim that bulk "cannot resolve a correlation spectrum at all" is overstated. Asks for a pseudobulk GMP-Cor comparison.

---

## 2. Overall strategy

1. **Adopt Option 2 explicitly** in the cover letter: "We followed the reviewer's preferred Option 2 …". Reframe the biology around *what induced the arrest* (natural nutrient depletion vs targeted interference with translation). Drop the claim that entry kinetics or regulatory failure define the state.
2. **Define Dis-Arrest operationally, as a state**: a growth-arrested state with low transcriptome-wide coordination (low GMP-Cor), plus the associated phenotypes (broad lag distribution, increased persistence on recovery). Say explicitly that entry kinetics and mechanism are *not* part of the definition, and that whether it reflects network failure or an evolved bet-hedging programme is open. Use this one definition in the Intro, Results and Discussion.
3. **Make GMP-Cor the main contribution** (#3 says so twice). Make the limits of the method explicit: sampling requirements, sparsity, mixtures.
4. **Add 4–6 computational analyses** (Section 4). Most use existing data and code already in this repo.
5. **Optional cheap wet-lab work** (Section 5): phenotype-only experiments (microscopy, plate reader, ScanLag, kill curves), no sequencing. Treat them as additions, because Option 2 does not require them. Only add one if it is cheap *and* either outcome is reportable.

---

## 3. Point-by-point suggestions

### Reviewer #3

#### 3.1 Prior work and terminology
**Reviewer:** Acknowledge decades of work on gradual vs abrupt change (Wayne & Hayes 1996 *M. tb* hypoxia, PMID 8675308; PMID 26442507; Refs 1, 5, 7; Gervais et al. 2026, PMID 42387107). Justify the new names or drop them.

**Suggested response:**
- Add a paragraph to the Introduction that cites all the listed PMIDs and Refs 1, 5 and 7. Say what is already known: entry route affects physiology, and abrupt shifts can be handled by dedicated regulation.
- Say what is new: (i) a quantitative, transcriptome-wide, single-cell measure of coordination (GMP-Cor) with an analytic null; (ii) showing that different arrest-inducing perturbations give different coordination states at matched depth; (iii) linking those states to lag and persistence phenotypes.
- **Names: recommend keeping them but redefining them.** Present "Reg-Arrest" and "Dis-Arrest" as short labels for the *regulated* and *disrupted* states of Ref. 1 (your own earlier terminology, which helps). Say in one sentence that they name the *state measured by GMP-Cor*, not the route into it. Then "abrupt", "gradual" and "acute" drop out of the definition. If the team is not attached to the names, dropping them in favour of "regulated / disrupted growth arrest" is also acceptable to #3, but means a larger rewrite of figures and text.
- Remove "abrupt" and "acute" from figure labels (e.g. Fig. 1) where they describe *growth arrest*. "Abrupt *exposure to* SHX" is fine.

#### 3.2 Abrupt arrest ≠ regulatory failure; SHX timescale; reframing
**Reviewer:** Bacteria have mechanisms for sudden change. SHX arrest (~40 min) is as slow as Gervais' "gradual" arrest (~45 min). Suggests reframing as nutrient depletion vs targeted translation interference.

**Suggested response:**
- **Accept the reframing.** Rewrite the title, abstract and Results headings so that the contrast is "growth arrest from natural nutrient depletion" vs "growth arrest from targeted interference with translation (SHX, VapC)".
- Answer the direct question ("what distinguishes an acute stress that activates a regulated response from one that overwhelms it?") honestly: the data do not tell us in general. Within this study the distinguishing feature is the measured state (GMP-Cor), not the timescale. Put this in the Discussion as an open question, and propose how to test it (e.g. titrating stress intensity and measuring GMP-Cor).
- Use the Gervais comparison yourselves: "SHX-induced arrest occurs on a timescale comparable to gradual starvation in Gervais et al., indicating that the difference we measure is not explained by arrest kinetics." This turns the criticism into support for the state-based definition.

#### 3.3 Contradiction between Intro (lines 35–38), Results (124–131, 379–380) and Discussion (488–498)
**Suggested response:** Fix with the single operational definition from Section 2. Specifically:
- Intro 35–38: remove "acute stress overwhelms the regulatory network → uncontrolled entry". Replace with the state definition.
- Results 379–380 (VapC): present it as evidence that Dis-Arrest can *develop during* arrest. Cells enter an arrested state and coordination decays over time (VapC time course). This supports the state-based definition.
- Discussion 488–498: keep the open question (failure vs evolved variability). It is now consistent with the rest.
- In the response, give a table of each changed sentence with old and new line numbers.

#### 3.4 Experimental design (SHX choice, abrupt nutrient removal, generality, KLYR)
**4.1 Abrupt nutrient removal in batch.** No sequencing is possible, but a phenotype-level experiment is cheap. See **Section 5, E1**. In the text, acknowledge that abrupt nutrient removal was not tested transcriptomically, so the conclusions are restricted to the conditions studied.

**4.2 How abrupt is SHX arrest; generation time.**
- Report the **pre-SHX doubling time** from the mother-machine exponential tracks (`microscopy/all_positions_exp.csv` / pre-addition frames of `all_positions_shx.csv`). The data exist, so this is easy.
- Adopt the reviewer's wording: "abrupt *exposure* to stress, not abrupt growth arrest".
- See 3.5 for the quantitative arrest-time statistics.

**4.3 Generality (both inducers target translation; chloramphenicol).**
- Text: say explicitly that both Dis-Arrest inducers interfere with translation and tRNA function. Generalising to other arrest types (energy depletion, envelope stress, natural fluctuations) is future work. Remove wording implying Dis-Arrest is a general phenomenon across stresses. Note that low GMP-Cor may be a consequence of prolonged translation interference. This is a legitimate, interesting hypothesis that GMP-Cor makes testable.
- Optional: E1/E3 in Section 5 give phenotype-level evidence on generality without sequencing.

**4.4 KLYR (relA/spoT) and no WT + SHX transcriptome.**
- **Concede the logic point.** The current argument (KLYR can do Reg-Arrest) shows the mutations are not *sufficient*. It does not show they don't *contribute*. Rewrite lines 550–553 to say that the relaxed stringent background is plausibly *part of the mechanism*: SHX in KLYR removes the main regulator of the amino-acid starvation response. Framing it as "removing the regulator produces a decoordinated state" is consistent with the reframed paper, and arguably more informative than presenting it as a nuisance.
- Correct the earlier rebuttal statement that Fig. S16B (MG1655 lag times, no SHX) is a comparison of SHX responses. #3 noticed this. Acknowledge it directly.
- Acknowledge the limits of the bulk Reg-Arrest ± SHX experiment, as requested (SHX added to stationary cells ≠ gradual exposure of growing cells; bulk profile correlation ≠ GMP-Cor).
- Optional cheap phenotype experiment: **Section 5, E2** (MG1655 + SHX vs KLYR + SHX, and a gradual SHX ramp in KLYR).

**4.5** Answer in one line: "We chose Option 2", and list where the scope was narrowed.

#### 3.5 Lines 147–148 "uniform division arrest"; elongation vs division timing
**Suggested analysis (easy, existing data):** `microscopy/halt_times_all.csv` (259 tracks) plus the SHX position tracks.
- Report the median, **mean**, IQR, and the **time by which 95% of cells meet the elongation-arrest criterion**. Treat tracks that never meet it within the observation window as right-censored (Kaplan–Meier estimate of the time-to-arrest curve; report the censored fraction).
- Report the **division-arrest** time distribution separately (time of the last division after SHX).
- Plot both cumulative curves in Fig. S14 so that "no division after 40 min" and "elongation arrest up to >200 min" are both visible and clearly about different events.
- Replace "uniform" with "population-wide division arrest within 40 min; elongation arrest was more variable (median X, 95% by Y min)". Fix the S14 legend sentence "no track showed clear growth or division after 40 min", which conflicts with the elongation data.

#### 3.6 Sparsity, detection distribution, rare subpopulations
**Text:** Add a Discussion paragraph on (a) the advantage: GMP-Cor pools weak pairwise signal across thousands of genes, so it extracts information from sparse data where single-gene analyses fail; and (b) the limitation: a mean of 50–200 genes per cell says nothing about rare subpopulations, and GMP-Cor is a population-level statistic.

**Suggested analyses:**
- **Supplementary figure: per-cell distributions** (histograms or violins) of detected genes and mRNA UMIs per dataset. Exclude rRNA: 16S is about 92% of raw counts, so total-count distributions are misleading. Cheap, and it doubles as part of the dataset table #5 asks for.
- **Rare-subpopulation detection limit (simulation):** plant a coordinated subpopulation at frequency f = 0.1, 0.5, 1, 2, 5, 10, 20% in an uncorrelated (or Dis-like) background at the experimental n, p and sparsity. Report the f at which GMP-Cor rises above the permutation null. This gives a quantitative statement ("GMP-Cor detects a coordinated subpopulation only above ~X% of cells"), which is exactly the nuance #3 wants readers to understand. Reuse `simulations.py` / `subpopulation_mixing_run.py`.

#### 3.7 Zeros, dropout, and subpopulations with *different wiring*
This is #3's sharpest technical point, and the existing S6A–B analysis does not address it. That analysis varied expression *levels*; `inverted_subpopulation_mixing_run.py` inverts the expression ranking, not the gene–gene graph.

**Suggested analysis (high value, simulation only):** a **"rewired-mixture" simulation**.
- Population A has block structure G_A. Population B has the *same gene means* but a different block structure G_B: genes reassigned to different blocks, so which genes track which differs. Vary the fraction of rewired genes (0, 25, 50, 100%) and the mixing ratio (1, 5, 10, 25, 50%).
- Compare the mixture's GMP-Cor with each pure population at matched n and p, and with a truly dysregulated population (low ρ).
- Expected result (to verify): the pooled correlation is roughly the weighted average of C_A and C_B, so mixing can *dilute* each module. Fully rewired 50:50 mixtures may reduce GMP-Cor below either pure population, but not to the Dis-Arrest level unless the modules are tiny. Whatever the outcome, report it. If mixtures *can* produce low GMP-Cor, say so and bound it ("would require ≥k distinct wiring programmes at comparable frequencies, none of which appear as clusters in the UMAP").
- **Experimental counterpart (existing data):** mix two *high*-GMP-Cor populations that run different programmes (Exponential + Reg-Arrest) at 50:50 and 5–10:90–95, on the **shared gene panel** at matched n. The earlier dataset-mixing log warns that union panels with zero-filled genes inflate mixtures artificially. If the mixture stays well above Dis-Arrest values, that is direct evidence that low Dis-Arrest GMP-Cor is not a mixing artefact.
- **Fix lines 257–259**, which say subpopulation structure cannot produce a reduced signal. The rebuttal to #1 conceded it can. Replace with the bounded statement from the simulation.

**Dropout vs true absence:** state plainly that a zero cannot be classified as biological or technical in any single cell. Explain why GMP-Cor is still informative: (i) the scramble null keeps each gene's full marginal distribution, zeros included, so dropout affects the empirical spectrum and the null equally; (ii) the noise ladder already in the repo (`eigenvector_validation.py`: R_oracle → latent → true counts → observed) shows how much structure survives sampling dropout. Cite it in the Discussion, not only in the SI. Also show the depth-matched comparison: with rRNA removed and detection matched, Reg ≈ 25 vs Dis ≈ 2.7, so the Dis-Arrest decrease is not a detection artefact.

#### 3.8 Why single-cell? Bulk wording; pseudobulk GMP-Cor
**Text:** Rewrite the "bulk cannot resolve a correlation spectrum at all" statement. Suggested framing: a correlation spectrum needs many independent observations of *one* condition (n comparable to or larger than p). Bulk compendia (e.g. PRECISE/iModulon, PMID 31797920) give across-condition covariance, which is a different quantity. Within-condition bulk replicates are usually 3–10, far too few for p ~ 2000 genes. Single cells give n ~ 10³ observations of one condition in a single experiment. Accept the chicken analogy.

**Suggested analysis (existing data, recommended; #3 asked for it specifically):** **pseudobulk GMP-Cor**.
- For each condition, pool cells into groups of m = 1, 5, 10, 20, 50 and sum the counts. Compute GMP-Cor on the pseudo-samples.
- Fix the number of observations by choosing p so that α = p/n stays constant, e.g. the top-variance genes. Otherwise the change in n dominates.
- Show how GMP-Cor and the leading eigenvalue relative to the null change with m, for Reg vs Dis. This directly tests "single-cell GMP-Cor behaves oppositely to bulk-level measures". If that claim does not hold up, remove it.
- `results/aggregated_sc/` and `scripts/bulk_*` likely contain reusable pieces.

#### 3.a Correlation ≠ regulation: mapping to known networks
#3 is "not calling for" this, but a **RegulonDB-based enrichment** answers the core objection cheaply. `reference_regulondb_api` notes a working GraphQL route.
- Classify gene pairs as TF→target, co-regulated (same regulon or operon), or unrelated.
- Test whether the correlation magnitude of known regulatory pairs is higher than matched random pairs in Reg-Arrest and Exp, and **preferentially reduced in Dis-Arrest** (depth- and detection-matched, with permutation p-values).
- A positive result is the strongest available support for "transcriptional coordination as a proxy for regulatory function". A null result still lets you write the limitation paragraph #3 asks for. Low risk, a few days of work.
- In the text, also propose future validation (targeted deletions of hub TFs, smFISH for selected pairs).

#### 3.b Fig. 1A panel order
Call out the top panel first, or swap the panels.

#### 3.c Figs 1B/1C (published data); kill-curve confusion
- Move 1B and 1C to the SI as requested (or keep only a schematic in Fig. 1).
- Explain in the legend why Reg-Arrest shows no biphasic killing: ampicillin is applied **during recovery from the arrest-inducing stress** (not to the arrested culture). Reg-Arrest cells resume growth synchronously and are killed. Persisters are below the 10⁻⁵ detection limit. State that this is consistent with Rotem et al., where both states were tolerant *while arrested*.
- Replace "recovery phase" with "during regrowth after removal of the arrest-inducing condition".
- **Check the lab record** and make the Fig. 5B legend and Methods 781–785 agree: was ampicillin present on dilution, or added after 2 h in fresh medium? This is a factual inconsistency and must be fixed whichever is correct.

#### 3.d Lines 68–74 in plain language
Use the reviewer's A-activates-B / A-represses-B wording almost verbatim, and add the sentence "coordination is a proxy for, not equivalent to, regulatory function".

#### 3.e Fig. 1F
Add "cells were fixed before droplet encapsulation (Methods)".

#### 3.f Triggered persistence
State in the Introduction and Discussion that all conditions are forms of triggered arrest and the conclusions concern triggered persistence. Note that exponential cells serve only as a high-GMP-Cor reference and were not challenged with antibiotic.

---

### Reviewer #4
Thank them briefly. Optionally mention the repository and README, and that the simulation runners now write full parameter logs.

---

### Reviewer #5

#### 2.3a Clusters in Fig. 1H; Cluster 2 contains Reg cells; exponential excluded; cluster 0 not discussed
- **Supplementary table**: number and percentage of Reg-Arrest / Dis-Arrest (and Exp, if included) cells per cluster, per replicate.
- Rename "SHX cluster" to "**SHX-enriched cluster**" and give its composition in the text.
- **Why exponential was excluded**: explain in Methods (e.g. it dominated the embedding or the purpose was within-arrest structure). Alternatively, add a supplementary UMAP including exponential cells. Both are cheap. Note: `sample_2b` is Reg-Arrest (`reg3`), not exponential. Make sure no "exp" label leaks into the new tables, since several older UMAP files still carry it.
- **Cluster 0 GMP-Cor (mixed population)**: compute GMP-Cor per cluster at matched n and p, with **resampling intervals over cell draws**. **Caution, internal finding:** `dis_arrest_cluster_test` showed that within-Dis clusters track sequencing depth (AUC ≈ 0.94), and that Dis-Arrest GMP-Cor is very sensitive to which cells are drawn (range 0.03–12.6 across draws; leading mode carried by ~1–2 cells). Before reporting cluster values, check whether clusters 0/1/2 are confounded with depth, and report median ± spread over draws, not a single value. If cluster 0 is a depth cluster, say so. That is a useful and honest answer.

#### 2.3b Subsampling over a wider range
- Extend the analysis **above 1000 cells** using the deep pools (e.g. sample 15a has ~15,600 cells before equalisation; 13a ~1,600): n = 100, 250, 500, 1000, 2000, 4000, 8000 with ≥10 draws each, gene panel fixed.
- Plot GMP-Cor and the per-gene GMP-Cor vs n for a Reg-, a Dis- and an Exp-type dataset, with the analytic MP edge. Define a convergence criterion (e.g. CV < 10% and within 10% of the plateau) and report the **minimum recommended n** per condition type. This turns the request into a methods guideline.
- Add Ma et al. (BacDrop) if your own data run out at the high end. Note that GMP-Cor depends on n through the MP edge and on p (it is extensive). Explain this in the text so that a slow rise with n is not read as non-convergence.

#### 2.3c Dataset overview table
Build it from `results/data_metrics/data_metrics.csv` plus barcode stats. Columns: dataset, condition, replicate, platform, cells before and after calling, genes in panel, mean and median detected genes per cell, mean and median **mRNA** UMIs per cell (rRNA excluded) and total UMIs, rRNA fraction, UMI thresholds, dispersion threshold, number of genes used, GMP-Cor with CI, permutation p. Use `data_metrics.csv`, not the stale `test8.csv`.

#### 2.4a External datasets on a non-10x platform
- Agree that BacDrop is also 10x-based, and soften the claim to "different chemistry (random priming vs targeted probes) on the same droplet platform".
- Add **one or two combinatorial-indexing or plate-based datasets**. Candidates (verify accessions and conditions before committing):
  - **PETRI-seq** (Blattman et al. 2020): *E. coli* and *S. aureus* across growth phases.
  - **microSPLiT** (Kuchina et al. 2021): *B. subtilis* across a growth curve, including transition to stationary phase. This would also test a "natural nutrient depletion" trajectory.
  - **MATQ-seq** (Imdahl et al. 2020): *Salmonella*. Plate-based with few cells, which may fall below the n your subsampling analysis says is needed. If so, say so; it is itself a useful statement of the method's limits.
- The most compelling result would be GMP-Cor rising from exponential to early stationary in microSPLiT or PETRI-seq. This is consistent with Reg-Arrest and comes from an independent lab and platform.

#### 2.4b Cancer dataset in abstract
**Recommend removing it from the abstract** and keeping it as a short SI demonstration, with one Results sentence pointing to it. This costs little and removes a reviewer objection.

#### Minor
- **Fig. 1 legend**: define Reg-/Dis-Arrest, AMP, SHX, and every other abbreviation.
- **Reg-Arrest growth (lines 558–560)**: state exactly whether cultures were grown *for* 24 h (reaching stationary phase within that time) or held *in* stationary phase for 24 h, with the inoculum, medium, volume and temperature.
- **Plasmid-derived probes**: explain why they were in the probe panel (e.g. strain and reporter verification, plasmid-borne genes of the VapC/reporter constructs) and why they were removed (plasmid copy-number variation would dominate the correlation structure). **Check this before answering:** the dataset-mixing log notes that the published drop list is **case-sensitive**, so lower-case reporter genes (`laci`, `ampr`, `gfp`, `kanr`, `mcherry`, `tetr`) survived into some published per-sample values. `laci` was ~38% of counts in `Expira_biorep_t0A`. If so, the Methods statement that plasmid probes were excluded is not accurate for all datasets. Either re-run with case-insensitive removal and update the numbers, or describe exactly what was removed. Do this **before** the response goes out.
- **Fig. 5C/D**: add UMAP 1/2 axis labels.
- **Fig. 5I**: replace the 3D lag-time plot with 2D overlaid histograms, ECDFs or a ridgeline plot.

---

## 4. Suggested computational analyses, by priority

| # | Analysis | Answers | Data | Effort |
|---|---|---|---|---|
| C1 | Elongation/division arrest statistics: mean, 95% time with KM censoring, pre-SHX doubling time | #3.5, #3.4.2 | `microscopy/` | ½ day |
| C2 | Dataset overview table + per-cell detection distributions (rRNA excluded) | #5 table, #3.6 | `data_metrics.csv`, filtered matrices | ½–1 day |
| C3 | Cluster composition table + per-cluster GMP-Cor with resampling and depth check | #5 2.3 | scanpy outputs, `cluster_gmp_cor*.py` | 1 day |
| C4 | Extended subsampling 100 → 8000 cells, minimum-n guideline | #5 2.3 | deep pools (15a, 13a) + Ma et al. | 1–2 days |
| C5 | Pseudobulk GMP-Cor vs pooling size at fixed α | #3.8 | existing matrices, `aggregated_sc/` | 1–2 days |
| C6 | Rewired-mixture + rare-subpopulation simulations; Exp+Reg experimental mixtures on the shared panel | #3.7, #3.6, lines 257–259 | `simulations.py` | 2–3 days |
| C7 | RegulonDB pair-enrichment of correlations, Reg vs Dis | #3.a, #3.2 framing | RegulonDB GraphQL | 2–3 days |
| C8 | One non-10x external dataset (PETRI-seq or microSPLiT) | #5 2.4 | public GEO | 2–4 days |
| C0 | **Audit: plasmid/reporter probe removal (case sensitivity)** | #5 minor; integrity | all matrices | ½ day, **do first** |

C0–C3 are essential. C4–C6 directly answer explicit requests. C7–C8 strengthen the paper and are recommended if time allows.

---

## 5. Optional cheap wet-lab experiments (no sequencing)

None of these is required under Option 2. They measure **phenotypes** linked to Dis-Arrest in the paper (arrest kinetics, lag-time heterogeneity, ampicillin survival during regrowth), *not* GMP-Cor. The text must present them that way. Each uses equipment already in use (mother machine, plate reader, ScanLag, kill curves) and takes about 1–2 weeks.

| # | Experiment | Answers | Interpretation either way |
|---|---|---|---|
| **E1** | **Abrupt carbon/nutrient removal in batch**: wash or filter exponential cells into carbon-free medium. Measure OD and microscopy arrest kinetics (expect ~5 min), ScanLag lag distribution after re-feeding, and ampicillin survival during regrowth. Compare with gradual depletion and with SHX. | #3.4.1, 4.2, 4.3 | Reg-like phenotypes (narrow lag, low survival) support the reframing: translation interference, not abruptness, drives the Dis-like phenotype. #3 called this "an important finding". Dis-like phenotypes support generality beyond translation. **Either outcome is reportable.** |
| **E2** | **SHX in a relA⁺ strain (MG1655) vs KLYR**, plus a **gradual SHX ramp** in KLYR. Same phenotype read-outs. | #3.4.4 | If MG1655 + SHX gives Reg-like phenotypes, the stringent response is *required to stay coordinated*. This fits the "removing the regulator" framing and turns #3's objection into a result. If MG1655 also gives Dis-like phenotypes, the KLYR concern is weakened. |
| **E3** | **Chloramphenicol arrest** (bacteriostatic dose): same read-outs. | #3.4.3 | Tests whether *any* translation inhibition produces Dis-like phenotypes. Supports a mechanistic hypothesis for the Discussion. |
| E4 | *(more effort)* **Two-colour smFISH/HCR-FISH** for 2–3 known co-regulated gene pairs (from C7) in Reg vs Dis cells. Measure per-cell correlation. | #3.a, #3.7 | Direct single-cell validation of loss of correlation for known regulatory pairs, independent of sequencing. Fluorescent protein reporters are **not** suitable here, because SHX blocks new protein synthesis. |

**Recommendation:** if any wet-lab work is done, **E1 + E2** give the most value for the cost. They can run in parallel in the same week, because the read-outs are shared. Commit to E1/E2 only if they fit the resubmission timeline. #3 says explicitly that the text-only route is acceptable.

---

## 6. Points to check before writing the response

1. **Plasmid probe removal** (C0): the published values may include lower-case reporter genes.
2. **Fig. 5B legend vs Methods**: was ampicillin added immediately or after 2 h?
3. **Lines 257–259** contradict the rebuttal to #1 and must change.
4. **Earlier rebuttal claim about Fig. S16B** (MG1655 as an SHX comparison) was inaccurate. Acknowledge and correct it.
5. **Depth confound in within-Dis clusters** (dis_arrest_cluster_test): look at it before reporting any cluster-level GMP-Cor to #5.
6. **"exp" label for sample_2b** in older UMAP files: make sure the new cluster composition table calls it Reg-Arrest.
7. Use `data_metrics.csv`, not `test8.csv`, for every number quoted in the response.
