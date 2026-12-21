# Review of `Response_to_reviewers.docx` (draft of 2026-12-21)

The draft was checked against the reviewer letter, the manuscript PDFs, the comment drafts in this folder and the result files in `results/` and `microscopy/`.

Sections:
1. Inconsistencies that cut across comments.
2. Comment-by-comment notes: where the answer misses the reviewer's point, and what to add.
3. Analyses, in order of priority.
4. Responses that are missing.
5. Minor edits to wording.

---

## 1. Inconsistencies across comments

### 1.1 What defines Dis-Arrest (comments 1, 2, 3 vs 4.1 and 4.2): most important
- **Comments 1–3** say the state is defined by its outcomes. They say entry rate is no longer part of the definition, and that comparisons between abrupt and gradual arrest have been removed.
- **Comment 4.1** brings the old definition back. It says the stress must overwhelm the network, "either by being too abrupt … or by being too disruptive", and that in KLYR "we consider the timescale to be the main reason for the entry into Dis-Arrest".
- **Comment 4.2** presents the slow, heterogeneous elongation arrest as "a hint that the cells are indeed dysregulated".
- **The reviewer will read these side by side.** Choose one position and use it everywhere. Suggested position:
  - Dis-Arrest is defined by the state (low GMP-Cor, broad lag, envelope sensitivity).
  - The mechanisms that may produce it are hypotheses, stated once in the Discussion: no time to adapt in KLYR, the missing stringent response, prolonged translation interference.
  - In 4.1, replace the paragraph from "The main point is that the stress must overwhelm…" onward with that framing.

### 1.2 `sample_2b` is excluded in one answer and used in two others (Reviewer 5, 2.3; Reviewer 3, comment 8)
- **Reviewer 5, 2.3:** the draft says the mislabelled "exponential" sample was excluded from the UMAP.
- **Cluster analysis:** `sample_2b` is not *plotted* in Fig. 1G–H: `figure1.py` drops batch "exp" at plotting time. Its 1,041 cells were, however, part of the data used to compute the embedding and the Leiden clusters. `scanpy/umap_coordinates_shx_paper_barcodes_20260818_142615.csv` assigns them to clusters 0, 1 and 2 (482, 545 and 14 cells). The per-cluster GMP-Cor that the same answer quotes (`results/cluster_gmp_cor/cluster_gmp_cor_fig1h_20261213_134025.txt`, "cluster 1: all" = 36.3) includes these cells, which are not shown in the figure. Saying "excluded from the UMAP" is therefore accurate for the plot only. Either recompute the UMAP and clusters without 2b, or say that it was hidden from the plot.
- **Pseudobulk:** the Reg-Arrest column of the table in comment 8 is the mean of reg1, reg2 *and* reg3 (= `sample_2b`).
- **Decide once:** either exclude `sample_2b` everywhere, or include it everywhere as Reg-Arrest and say so. The numbers change with the choice:

| Quantity | With 2b (in draft) | Without 2b |
|---|---|---|
| Cluster 1 GMP-Cor | 36.3 ("all") / 32.6 (Reg) | 41.4 |
| Cluster 0, Reg cells (median) | 3.8 | 2.3 |
| Pseudobulk Reg-Arrest, pooled, m = 1 / 2 / 5 / 10 / 20 | 29.2 / 22.3 / 11.0 / 5.4 / 3.2 | 26.8 / 26.4 / 14.0 / 7.0 / 4.3 |
| Pseudobulk Reg-Arrest, single-cell control | 28.8 / 16.6 / 13.3 / 8.8 / 4.9 | 26.3 / 20.6 / 17.2 / 11.1 / 6.5 |

- **Check that the main figures don't use it.** Before stating "all of our conclusions hold", confirm that no exponential-vs-arrest comparison in Fig. 3 uses `sample_2b` as an exponential control.

### 1.3 Wild-type + SHX (comments 2 and 4.4)
- **Comment 2** says SHX "produces a regulated arrest in a wild-type background", and that SHX added gradually or to stationary cells gives Reg-Arrest. It cites "lines 126–136; Fig. S16".
- **Lines 126–128** cite the literature (ref. 11), not your data. Fig. S16 is the figure the reviewer has just pointed out does not show SHX in MG1655.
- **Comment 4.4** then concedes there are no wild-type + SHX transcriptomes.
- **Fix:** in comment 2, say "has been reported (ref. 11; Kaplan et al. 2021)", not "we show".

### 1.4 Dropout (comment 7 vs comment 6)
- **Comment 7, third bullet** argues that dropout reduces GMP-Cor "similarly in every condition" within one technique.
- **Comment 6** says detection differs about twofold between samples (VapC Dis-Arrest vs some Reg-Arrest samples). If dropout lowers GMP-Cor, that difference matters.
- **Use the evidence you already have instead.** At matched detection, GMP-Cor still differs 6–9-fold between conditions (`reviewer3_comments6_7_response.md`, comment 6, point 1). Replace the bullet with that result.

### 1.5 Arrest-time numbers (comments 4.2 and 5)
- **Two denominators.** 4.2 uses the 155 cells with a halt time ("46% still elongating at 40 min"); comment 5 uses all 172 cells. Use 172 in both: 42–52% were still elongating at 40 min, depending on when the 17 untimed cells arrested.
- **Generation time.** The 50 min in 4.2 rests on n = 9 mother–daughter pairs (35 min with successive divisions, n = 22). Give n, or use the batch doubling time if you have it.

### 1.6 PETRI-seq replicates (Reviewer 5, 2.4)
- **"Independent" vs "technical".** The draft calls these "three independent exponential cultures … on three different dates". The analysis note (`analyses/petri_seq_gmp_cor.md`, line 19) calls the 2022-03-31 and 2022-05-27 samples "technical replicates".
- **The third culture may not be wild type.** The third population listed there is `metG_pre_20231016`. Confirm it is a wild-type culture before calling it one.
- **Two values rest on few cells.** The note also says cultures 1 and 3 have top modes carried by 5–6 cells. Add one clause on this, or quote the ≥20-cell values (4.2–6.2 vs 10.9).

### 1.7 The pseudobulk table (comment 8)
- **Draws.** The text says "four draws per m" and "averaged over 3 samples per condition". The run behind these numbers (`results/pseudobulk_gmp_cor/raw/pseudobulk_gmp_cor_20261216_150151.*`) used 20 draws, and Reg-Arrest includes 2b (see 1.2).
- **One statement doesn't match the table.** "Correlations across group averages are reduced only slightly more than the single-cell control" fails at m = 2, where pooled (22.3) is *above* the control (16.6). It also fails for the exponential sample, which is not shown:

| m | Exp pooled | Exp single-cell control |
|---|---|---|
| 1 | 32.3 | 32.1 |
| 2 | 3.8 | 6.5 |
| 5 | 0.9 | 6.3 |
| 10 | 0.2 | 2.3 |

  In exponential cells, averaging removes correlation much faster than losing observations does. This partly supports the original claim for growing cells, probably because cell-cycle and growth-rate covariation averages out. Show it rather than leave it out; the reviewer may ask for it.
- **Dis-Arrest needs explaining.** Pooled Dis-Arrest *rises* (2.5 → 5.5), driven by sample 13a (2.6 → 11.5). Its single-cell control jumps from 2.4 to about 10 at N = 500, with an SD near 10. At small N, GMP-Cor is noisy and can be carried by a few cells. Say this, and give the Dis-Arrest control column. Without it, readers can't judge the sentence "in pools of 10 or more cells Reg-Arrest becomes comparable to Dis-Arrest".
- **Wording.** "Remains slightly higher than the pooled GMP-Cor for N < 200" → "for N ≤ 200".

---

## 2. Comment by comment

### Reviewer 3

**Comment 1: partly answered.**
- **Names.** The reviewer asks why the new names are better than the existing ones, or to drop them. The draft says they "abbreviate" refs. 1 and 2, but the reason for keeping them only appears at the end of comment 2. Move it here, in one sentence: e.g. they continue the terminology of refs. 1–2 and name the state rather than the entry route.
- **Gervais et al.** Check the claim that abrupt and gradual carbon starvation give "a similar, homogeneous expression program" against `references/reviewer3_pmids.md`. Gervais et al. report different times to arrest, and the reviewer cites them for exactly that.

**Comment 2: answered, with one gap.**
- **The reframing.** The reviewer proposes describing the conditions as "nutrient depletion vs targeted interference with protein synthesis". The draft keeps the labels but never says whether it adopts the substance. Say that the inducers are now named explicitly wherever the conditions are compared (as 4.3 implies), and that the labels are kept for the state.
- **Vague claim.** "We have reason to believe that what generates them is an overwhelmed regulatory network": give the reason (e.g. the weak RpoS regulon induction, the falling GO coherence) or delete the clause.

**Comment 3: too short.**
- **Name the changes.** The reviewer lists four places that disagree: Intro 35–38, Results 124–131, VapC at 379–380, Discussion 488–498. Say what changed in each.
- **VapC.** VapC cells first enter a regulated arrest and later become disrupted. This *supports* a state-based definition. Say so.
- **Open question.** Say that the question of failure vs an evolved mechanism is kept open in the Discussion.

**4.1: misses the point.**
- **The question was not answered.** The reviewer asks why abrupt nutrient removal was not done in batch, since it is feasible there. The draft does not say why.
- **An unsupported fact.** The draft states as fact that "abrupt nutrient removal actually gives a regulated phenotype". It has no data or citation. If it rests on Gervais et al. or Manzanarez et al., cite them and say it was not tested here.
- **Abruptness returns.** The second half brings abruptness back (see 1.1).
- **What to say instead:** state that the experiment was not done and list it as a limitation. Give the prediction (a regulated arrest), and say why either outcome would be informative, as the reviewer says.

**4.2: answered.**
- **The size argument needs a caveat.** SHX blocks protein synthesis, which may prevent reductive division regardless of regulation. Add a caveat, or present the size difference as an observation, not as evidence of dysregulation (see 1.1).

**4.3: misses the core question.**
- **The core question.** The reviewer asks whether low GMP-Cor is a feature of Dis-Arrest or of prolonged interference with translation. The draft answers only "generality is future work".
- **Add:**
  - Both inducers target translation, by different mechanisms and in different strains.
  - The translation-interference explanation cannot be excluded.
  - The specific sentences on generality that were removed (e.g. lines 45–46, 483–484; see `reviewer3_comment4_response.md`).

**4.4: misses two points.**
- **The round-1 error.** The reviewer says the round-1 answer about MG1655 in Fig. S16B was wrong (no SHX; lag times, not correlations). The draft does not acknowledge this. Add one sentence accepting it.
- **The bulk experiment.** The reviewer asks you to acknowledge its limits (SHX added to stationary cells is not gradual exposure; bulk correlation is not GMP-Cor). The draft instead calls it "the best evidence we have that the transcriptome aligns almost perfectly with the regulated phenotype". Replace this with the acknowledgement.

**4.5: fine.**
- Make sure every item in the list ("removed …") is actually done in the text. "Membrane damage" should match the wording in the manuscript (envelope sensitivity / SDS).

**Comment 5: partly answered.** Compare with `reviewer3_comment5_response.md`.
- **The 95% time is missing.** The reviewer explicitly asked for it while accounting for cells that did not arrest. The draft gives the 95th percentile of the 155 timed cells (133 min) only. Add: 95% of the 172 cells had arrested by 130–170 min.
- **The mean.** The reviewer asked for it. The draft reports it (52 min) but then says you present median and 95th percentile instead. Report all three.
- **SD = 66 min.** Not addressed. The data give 34 min.
- **Legend count.** "234 evaluable tracks" in the S14 legend adds events to tracks. Correct it.
- **"Uniform."** The sentence "'Uniform' is correct only for division, and only in comparison to the time at which we collected growth arrested samples. When comparing to the growth rate before stress, 40 min cannot be considered uniform" mixes uniformity with speed. Suggested: "'Uniform' applies only to division, which stopped in all cells within 40 min. Elongation stopped over a broad range of times, so we removed the word."

**Comment 6: answered, with three problems.**
- **Gene pairs.** "Roughly 2000 genes across 1000 cells, which give 2 × 10⁶ pairs": the pairs come from the genes alone (2000 × 1999 / 2 ≈ 2 × 10⁶). Write "about 2 × 10⁶ gene pairs, each estimated from about 1,000 cells".
- **Garbled sentence.** "When a covarying pattern is shared across many cells and genes, or a small number of cells" is unclear. Probably meant: "shared by many genes, across enough cells; a pattern confined to a few cells must be very strong to be detected".
- **A self-inflicted admission.** "We take the highly expressed cells, enriching the metabolically active, non-persister population" says the cell calling selects against persisters. That may be true, but if you keep it, present it as a limitation rather than in passing.
- **A contradiction.** "All cells are expected to be in the same growth state" conflicts with the broad lag-time distribution, the defining phenotype of Dis-Arrest. Suggested: "all cells were exposed to the same treatment".

**Comment 7: answered.**
- **Zeros.** Mention that counts are normalized per cell before correlation (from `reviewer3_comments6_7_response.md`). Otherwise the reviewer may ask whether differences in cell depth create correlations that the gene-wise permutation null does not remove.
- Replace the third bullet (see 1.4).

**Comment 8: mostly answered; three gaps.**
- **The specific claim is not withdrawn.** The reviewer's objection is to lines 257–258, "A reduced correlation signal therefore cannot be produced by subpopulation structure". The draft says it softened "subpopulation structure elevates GMP-Cor". Quote the actual sentence and say it was removed or rewritten.
- **Rare and slightly different subpopulations.** The reviewer asked about both and noted they can be simulated; the draft does not address them (see analysis 3.2).
- **The UMAP paragraph is defensive.** "Extremely difficult if not impossible to identify … raises the question of whether it exists" turns an undetectable confound into a reason to dismiss it. The stronger argument is already in your table:
  - Mixing two differently wired, coordinated populations gives 11.3.
  - Experimental Dis-Arrest gives 0–5.
  - So a two-way mixture of this kind cannot by itself bring a regulated population down to Dis-Arrest values.
  - Use this, then show how the value falls with more subpopulations (analysis 3.2).
- **Simulation vs experiment.** The simulated regulated values (16–20) are lower than the experimental Reg-Arrest values (~27–30). Say they are on the simulation's own scale.

### Reviewer 5

**2.3, clusters:**
- **`sample_2b`.** See 1.2.
- **Evidence for the depth explanation.** The explanation (cluster 0 is low depth) is supported by median counts: 27 in cluster 0 vs 125.5 in cluster 1 and 53 in cluster 2. Add these numbers.
- **Disclosure.** The disclosure about the mislabelled sample is important and correct to make. Add where it is now stated in the Methods.

**2.3, subsampling:** the numbers match `bacdrop_subsampling_20261220_131127.txt`. Minor: at 500 cells, only about 1,760 of the 2,000 genes are kept (genes with zero counts drop out). "Fixed panel of 2,000 genes" is therefore approximate at small n.

**2.4, PETRI-seq:** see 1.6.

---

## 3. Analyses, in order of priority

| # | Analysis | Why | Effort |
|---|---|---|---|
| 3.1 | **TO DO (decided: exclude `sample_2b`).** Recompute the cluster composition table and per-cluster GMP-Cor without the `sample_2b` cells. Keep the existing UMAP coordinates and Leiden clusters. Command: `python scripts/cluster_gmp_cor_fig1h.py --exclude-2b` (the flag was added 2026-12-21; the gene panel becomes the intersection of the 4 remaining samples, so it will differ from 1,094 genes). A first run at the defaults (750 cells, 15 draws) was stopped unfinished after about 10 min; no outputs were written. Use `--draws 3` to match the previous run, or run it overnight. Then update the Reviewer 5, 2.3 answer: cluster values, cells per cluster, gene count. Also rerun the pseudobulk table without 2b and check the Fig. 3 inputs. | Two answers currently contradict each other (1.2). | ½ day |
| 3.2 | Extend the rewired-mixture simulation. (a) k = 2, 4, 8 differently wired subpopulations. (b) Unequal fractions down to rare (1–20%). (c) Partial rewiring (e.g. 10–50% of edges changed) for "slightly different" subpopulations. Compare the GMP-Cor reached with experimental Dis-Arrest. | Explicitly requested in comment 8. Also gives the detection limit for rare subpopulations (comment 6) at no extra cost. | 1–2 days |
| 3.3 | Pseudobulk: report all three conditions with both arms. Check whether the Dis-Arrest rise and the noisy controls are carried by few-cell modes (`top_mode_cell_pr`). | The current text is not supported by the full results (1.7). | ½ day |
| 3.4 | Fig. S14: cumulative arrest curves (division and elongation), with the 17 untimed cells shown as a band. Correct the legend (SD, 234, "abruptly"). | Comment 5. | ½ day |
| 3.5 | Confirm the PETRI-seq culture 3 identity and whether the replicates are independent. | 1.6. | 1 h |
| 3.6 | Optional: RegulonDB / EcoCyc pair enrichment of correlations, Reg vs Dis. | Would answer additional concern a with data rather than text. | 2–3 days |

---

## 4. Missing responses

- **Reviewer 3, additional concerns a–f.** None is answered: regulatory validation, Fig. 1A panel order, Figs. 1B–C to the supplement plus the Reg-Arrest kill-curve and "recovery phase" confusion, plain-language lines 68–74, fixation in Fig. 1F, triggered persistence. Concern c needs care: the reviewer reads Fig. 1C as contradicting Rotem et al., and the Fig. 5B legend contradicts the Methods (lines 781–785).
- **Reviewer 4.** No comments; a one-line thanks is enough.
- **Reviewer 5:**
  - 2.4 cancer dataset (remove it from the abstract).
  - Minor comments: abbreviations in Fig. 1; the Reg-Arrest 24 h protocol; plasmid probes; UMAP axis labels in Fig. 5C/D; the 3D lag plot in Fig. 5I.
  - 2.3 overview table: the answer says it was added but does not say where.
- **Placeholders** to fill: "lines [X–Y]", "Fig. SXX?", "Supplementary Fig. SX" (several), and "two regulated subpopulations ()".

---

## 5. Minor edits

### Typos and grammar

| Where | Current | Suggested |
|---|---|---|
| Comment 3 | "We thank the reviewer for out this inconsistency through the manuscript." | "We thank the reviewer for pointing out this inconsistency." |
| Comment 2 | "an hypothesis" | "a hypothesis" |
| Throughout | "et. al", "Kaplan et. al" | "et al." |
| 4.2 | "enviroment", "maintanance", "220min" | "environment", "maintenance", "220 min" |
| 4.3 | "the data presented … does not prove" | "the data … do not show" |
| 4.5 | "what the data supports" | "what the data support" |
| Comment 6 | "much more informative then" ; "is does not rely" | "than" ; "it does not rely" |
| Comment 8 | "comes for simulations" | "comes from simulations" |
| R5 2.4 | "Mcnulty et. al", "petri-seq" | "McNulty et al.", "PETRI-seq" |
| Comment 1 | "relA1, spoT1" | "relA1 spoT1" (as elsewhere) |

### Style (per the project's response guidelines: state the finding, the evidence and the change; one brief thanks at most)
- **Thanks.** Almost every answer opens with "We thank the reviewer…". Keep one thanks per reviewer and start the other answers with the finding.
- **4.1** opens with a two-clause thanks plus "which together with the previous comments has helped us clarify". Cut to the answer.
- **Comment 8:** "We thank the reviewer for pressing these points and for the clear analogies, which we found helpful" → "The analogies were helpful."
- **Hedges with no content:** "actually", "is a hint", "extremely difficult if not impossible". Remove or replace with the number that supports the statement.
- **End with the change.** Each answer should end with a short "Changes:" line giving the lines or figures changed. Several answers (3, 4.3, 7) currently end with "we added a few sentences".
- **Order in comment 6.** The paragraph moves between strength, limitation, strength and limitation. Reorder: (1) the distributions are now shown, (2) why GMP-Cor works on sparse data, with the detection-matched evidence, (3) the limits for rare subpopulations, (4) the changes.
