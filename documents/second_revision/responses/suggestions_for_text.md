# Suggestions for the manuscript text — second revision

Point-by-point replacement text for the resubmitted manuscript, prepared against:

- the reviewer letter `documents/second_revision/reviewer_letters/Revision2_letter.docx`;
- the updated response letter `documents/second_revision/responses/Response_to_reviewers.docx` (23 Dec 2026);
- the submitted manuscript `documents/manuscript/manuscript_figure_legends.pdf`, whose line numbers
  the reviewers quote and which this document uses throughout;
- the new analyses and figures in this repository (per-cluster GMP-Cor, platform comparison,
  rewired mixture, extended subsampling, pseudobulk, per-cell detection, eigenvector figure,
  dataset overview table, corrected Expira matrix).

**No edits have been made to any manuscript file.** `documents/manuscript/main.tex` is an older
draft (different title, different abstract, no RpoS paragraph) and does **not** correspond to the
submitted PDF. Decide first which source is authoritative; every line number below refers to the PDF.

Each item gives the current text, the replacement, the comment it answers, and — where a number or
a fact still needs confirmation — a bracketed note. Section G lists the global consistency checks;
read it before writing anything, because three of its items affect text that appears twice.

---

## Decisions this document assumes

The whole set of edits is internally consistent only if these six decisions hold. They are the
positions the response letter already takes. If one is rejected, the items marked with it change.

| | Decision | Where it comes from |
|---|---|---|
| **D1** | Dis-Arrest is defined by the condition of the arrested cell. The route into arrest, the speed of arrest and the underlying cause are not part of the definition. | R3 comments 1, 2, 3; letter |
| **D2** | "Abrupt" and "acute" are used only for the protocol (how the stressor is applied), never for the arrest, the state, or as a cause of disruption. | R3 2, 4.2; letter |
| **D3** | The names Reg-Arrest / Dis-Arrest are kept, and each condition is additionally named by its protocol where it is introduced. | R3 1, 2; letter |
| **D4** | Option 2: claims are restricted to the two translation-targeting conditions actually measured. Generality is a question, not a result. | R3 4.3, 4.5; letter |
| **D5** | Figs. 1B and 1C move to Extended Data; Fig. 1 is relettered. | R3 additional concern c |
| **D6** | `sample_2b` is reported as a regulated sample (Reg-Arrest 1, Extended Data Fig. S3E) and is included in Fig. 3E; it is not drawn in Fig. 1G,H and is excluded from the per-cluster analysis. | R5 2.3; `sc-condition-input-files`, 22 Dec |

---

## A. Abstract

### A1. Remove the entry-route definition — R3 comments 1, 2, 3 (D1, D2)

**Current (l. 3–6):** "In such cases, cells may enter a disrupted growth-arrest - a poorly adapted,
abrupt cessation of growth, characterized by a broad distribution of lag times upon stress removal
[1]."

**Suggested replacement:**

> In such cases, cells may enter a disrupted growth-arrest - a growth-arrested state characterized
> by a broad distribution of lag times upon stress removal [1], antibiotic tolerance and an impaired
> cell envelope [2].

"Abrupt cessation of growth" is the phrase the reviewer quotes back in comments 1 and 2, and the
mother-machine data (median 40 min to elongation arrest) do not support it. The replacement defines
the state by the measurements, which is the position taken everywhere else in the revision.

### A2. Restrict the scope of the measurement — R3 4.3, 4.5 (D4)

**Current (l. 8–9):** "In this study, we perform single cell RNA-seq on bacteria in disrupted
conditions."

**Suggested replacement:**

> In this study, we perform single-cell RNA-seq on bacteria in two conditions that lead to a
> disrupted growth-arrest.

### A3. Remove the cancer sentence — R5 2.4

**Current (l. 14–15):** "We demonstrate that GMP-Cor can extend to other biological systems, such as
persistent cancer cells, where it separates proliferating from drug-arrested cells[3]."

**Suggested action:** delete. The analysis stays in the Discussion (l. 540–543) and in Supp. Note 6,
as the letter states.

If a closing sentence is wanted, one that promises no biological insight:

> GMP-Cor requires only a single snapshot of single-cell data and is not restricted to bacteria.

---

## B. Introduction

### B1. The σS paragraph must not say that fast responses are impossible — R3 1, 2

**Current (l. 28–29):** "Crucially, such stress response regulatory programs require adequate time to
respond and high coordination."

**Suggested replacement:**

> Crucially, such stress-response programs coordinate the expression of many genes, and some of
> them are triggered within minutes of a sudden change in the environment [Hengge 2011].

Hengge 2011 (PMID 26442507) is one of the references the reviewer asks us to engage with, and it
reports σS stabilization within minutes. Leaving "require adequate time" in the text while citing
that review is the kind of internal contradiction comment 3 is about.

### B2. Acknowledge the earlier work and redefine the two states — R3 1, 2, 3 (D1, D2, D3)

**Current (l. 33–38):** "A classification has recently emerged that draws a fundamental distinction
between two archetypes of growth arrest: regulated (Reg-Arrest) and disrupted (Dis-Arrest)[2].
Reg-Arrest is a controlled entry into stationary phase, allowing the cell to activate mechanisms for
prolonged survival under stress. Dis-Arrest, in contrast, occurs when an acute stress overwhelms the
regulatory network, resulting in reduced adaptability, and uncontrolled entry into a distinct
growth-arrested state[1, 2]."

**Suggested replacement (l. 33–38; l. 39–44 are kept, with one change, see B3):**

> That bacteria respond differently to gradual and to abrupt environmental change has been known for
> decades. In *M. tuberculosis*, gradual oxygen depletion allows an ordered shift into nonreplicating
> states, whereas abrupt anaerobiosis kills the cells [Wayne 1996]. In *E. coli*, sudden starvation
> and sudden osmotic or acid shifts stabilize σS within minutes through dedicated regulatory
> shortcuts [Hengge 2011; 5, 7], and abrupt removal of a carbon source arrests growth within minutes
> and is followed by an ordered remodelling of the proteome, with almost complete survival
> [Gervais 2026]. The rate at which a stress is applied therefore does not by itself determine
> whether the arrested cell is adapted to it.
>
> A classification has recently emerged that draws a fundamental distinction between two archetypes
> of growth arrest: regulated (Reg-Arrest) and disrupted (Dis-Arrest) [1, 2]. We use these
> abbreviations for the regulated and disrupted states of refs. [1, 2], and, as in those works, we
> define them by the condition of the arrested cell and not by the stress that produced it.
> Reg-Arrest is a growth-arrest in which the stress-response program is executed: cells divide
> reductively, survive for long periods, and resume growth rapidly and uniformly once the stress is
> removed. Dis-Arrest is a growth-arrest in which these properties are absent: lag times upon stress
> removal are long and broadly distributed and lengthen with the time spent in arrest [1], cells are
> tolerant to antibiotics that target growth but have an impaired envelope [2], and - the subject of
> the present work - gene-gene correlations are reduced.

This single passage answers three of the reviewer's points: it credits the earlier literature
(comment 1), it stops defining the states by onset (comment 2), and it gives the one definition that
the Results and Discussion then use (comment 3).

### B3. Keep the "added value" sentences, but drop the treatment-history claim's overreach — R3 1

**Current (l. 39–44):** "The added value of the Dis-Arrest framework is a set of quantitative
predictions that do not follow from the absence of regulation alone. It establishes how to
distinguish between Reg-Arrest and Dis-Arrest without knowing the history of treatment. …"

**Suggested replacement of the first two sentences:**

> The value of this classification is that a culture can be assigned to one of the two states from
> measurements made on the arrested cells, without knowing the history of treatment, and that the
> same perturbation can produce either state depending on the strain and on the physiological state
> of the cells when it arrives (see Results).

Keep the three predictions that follow (l. 41–44) unchanged; they are the clearest statement in the
paper of what is new, and the reviewer explicitly asks what is new.

### B4. Narrow the generality claim — R3 4.3 (D4)

**Current (l. 45–46):** "Acute stress leading to Dis-Arrest can arise from a range of conditions such
as exposure to chemicals, unnatural starvation, or the immune response of the host, each targeting
distinct pathways [21, 1, 22, 23]."

**Suggested replacement:**

> Growth-arrest with the physiological hallmarks of Dis-Arrest has been reported for a range of
> conditions, such as exposure to chemicals, unnatural starvation, or the immune response of the
> host, each targeting distinct pathways [21, 1, 22, 23]. Here we measure gene-gene coordination in
> two of them.

### B5. Call out the top panel of Fig. 1A first, and move the published kill curves — R3 b, c (D5)

**Current (l. 49–51):** "When the stress triggering Dis-Arrest is removed (Fig. 1A - bottom panel),
the broadly distributed recovery times result in the coexistence of growing and non-growing tolerant
cells, leading to antibiotic persistence (Fig. 1B,C) [27, 25, 28]."

**Suggested replacement:**

> Cells that reach stationary phase by gradual nutrient depletion resume growth rapidly and uniformly
> once nutrients are replenished (Fig. 1A, top panel). In contrast, when the stress triggering
> Dis-Arrest is removed (Fig. 1A, bottom panel), the broadly distributed recovery times result in the
> coexistence of growing and non-growing tolerant cells. Applying a bactericidal antibiotic during
> this recovery kills the cells that regrow and spares those that remain arrested, producing
> antibiotic persistence in the disrupted culture but not in the regulated one (Extended Data
> Fig. S20A,B, reproduced from refs. [1, 2]) [27, 25, 28].

This also pre-empts the reviewer's confusion about the Reg-Arrest kill curve: the sentence now says
in the main text why the regulated culture shows no second phase. See E2 for the legend.

### B6. Plain-language correlation paragraph and the proxy caveat — R3 d

**Current (l. 68–74):** "Gene-gene correlations can serve as a measurable proxy for regulatory
interactions. For example, if gene A regulates gene B, their expression levels are dependent and they
are expected to be either positively or negatively correlated. When this pathway is dysregulated, we
should expect this correlation to be reduced [35]. If, indeed, Dis-Arrest originates from a loss of
gene regulation rather than the activation of specific pathways, the signature of this dysregulation
would be apparent in the loss of correlations between genes that belong to the impaired pathways."

**Suggested replacement:**

> Gene-gene correlations can serve as a measurable proxy for regulatory interactions. If gene A
> activates gene B, the expression of B is expected to rise as the expression of A rises (positive
> correlation); if A represses B, the expression of B is expected to fall as A rises (negative
> correlation). If the regulation of B by A is lost, the expression of B can no longer be predicted
> from that of A, and the correlation is reduced or lost [35]. Transcriptional coordination is
> therefore a proxy for regulatory function and not equivalent to it, a point we return to in the
> Discussion. If Dis-Arrest originates from a loss of gene regulation rather than from the activation
> of specific pathways, the signature of this dysregulation should appear as a loss of correlations
> between the genes of the affected pathways.

### B7. State that the study concerns triggered persistence — R3 f

**Suggested addition at the end of the Introduction (after l. 114):**

> All the growth-arrested states examined here are produced by an external trigger - nutrient
> depletion, SHX exposure, or toxin induction - so our conclusions concern triggered tolerance and
> persistence [15]. Exponentially growing cells serve only as a reference for a highly coordinated
> transcriptome and are not challenged with an antibiotic.

[Check that ref. 15 (Balaban et al. 2019) is the citation you want for "triggered"; it is already in
the reference list.]

---

## C. Results

### C1. The SHX condition: remove "what makes the arrest disruptive" — R3 2, 3, 4.4 (D1, D2)

**Current (l. 124–136):** "In contrast, Dis-Arrest is induced by abruptly exposing cells to serine
hydroxamate (SHX), a chemical inhibitor that blocks charging of tRNA, causing unnatural serine
starvation [21, 63, 64]. However, in a wild-type background, uncharged tRNA entering the ribosomal A
site activates RelA and triggers (p)ppGpp synthesis, which broadly represses rRNA and
ribosomal-protein transcription and results in a regulated arrest [11]. To reach a disrupted
growth-arrest by SHX exposure, we use an *E. coli* strain which carries relA1 and spoT1 mutations
leading to a relaxed stringent response. In this strain, abrupt SHX exposure arrests growth without
allowing proper regulation, which is what makes the arrest disruptive. Importantly, adding SHX to
cells already in Reg-Arrest reproduces the Reg-Arrest phenotype exactly … This suggests that the
important variable is the physiological state the cells are in when the stress arrives, and whether
they have time to adapt."

**Suggested replacement:**

> In contrast, Dis-Arrest is induced by adding serine hydroxamate (SHX), a chemical inhibitor that
> blocks the charging of seryl-tRNA, to exponentially growing cells, causing unnatural serine
> starvation [21, 63, 64]. In a wild-type background, uncharged tRNA entering the ribosomal A site
> activates RelA and triggers (p)ppGpp synthesis, which broadly represses rRNA and ribosomal-protein
> transcription and has been reported to result in a regulated arrest [11]. To reach a disrupted
> growth-arrest by SHX exposure, we use an *E. coli* strain carrying relA1 and spoT1 mutations, which
> lead to a relaxed stringent response. In this strain SHX blocks seryl-tRNA charging while the
> (p)ppGpp-mediated program that would normally organize the response to it cannot be mounted. The
> relaxed stringent response is therefore part of the perturbation and not a background we control
> for; we return to its contribution in the Discussion. Importantly, the same strain and the same
> stressor do not always produce Dis-Arrest: adding SHX to cells already in Reg-Arrest reproduces the
> Reg-Arrest phenotype exactly, with lag-time distributions that are indistinguishable with and
> without SHX (Extended Data Fig. S16A, adapted from Kaplan et al. [1]), and gradual addition of SHX
> to growing cells of this strain likewise produces a regulated arrest [1]. The state that is reached
> therefore depends on the physiological state of the cells when the stress arrives, and not on the
> stressor alone.

Three things change: the wild-type statement is attributed to the literature rather than read as our
own result (which is what comment 4.4 objects to), the causal "abrupt … is what makes the arrest
disruptive" is removed (comments 2 and 3), and the contribution of the genetic background is
acknowledged rather than denied (comment 4.4).

[Confirm that ref. 1 reports gradual SHX in KLYR, and whether Extended Data Fig. S16 shows it. If it
shows only SHX added at stationary phase, delete the "gradual addition" clause here and in C8/D7.]

### C2. Division arrest versus elongation arrest — R3 5 (and 4.2)

**Current (l. 144–148):** "Because the synchrony of the arrest matters for interpreting the population
as a single state, we measured it directly by time-lapse imaging in a mother machine, scoring every
elongation and division event (Extended Data Fig. S14, Methods). We observed a uniform division
arrest with no division events occurring more than 40 min after SHX addition."

**Suggested replacement:**

> Because the timing of the arrest matters for interpreting the population as a single state, we
> measured it directly by time-lapse imaging in a mother machine, scoring every elongation and
> division event (Extended Data Fig. S14, Methods). Before SHX addition, cells divided every 50 min
> (median of mother-daughter interdivision intervals, n = 9). Division stopped rapidly after SHX
> addition: of 62 validated division events, five occurred at or after SHX addition and none later
> than 40 min. Elongation stopped later and over a much broader range of times: for the 155 cells to
> which an arrest time could be assigned, the median was 40 min and the mean 52 min, with the latest
> cell arresting at 220 min, and 95% of the 172 cells followed after SHX addition had stopped
> elongating between 130 and 170 min. No cell was still growing at the end of the observation window,
> in which every cell increased in length by less than 18%, against a median length gain of about 80%
> over a window of the same duration before SHX addition. Division and elongation therefore stop at
> different times, and all cells are arrested long before the 24 h at which samples are collected.

"Uniform" is gone, the mean and the 95% time the reviewer asked for are both given, and the two
criteria are no longer conflated. The interpretation of the decoupling is moved to the Discussion
(D5), where the caveat belongs.

[Numbers: `microscopy/true_events.csv` via `documents/second_revision/responses/reviewer3_comment5_response.md`.
Two of them need a decision before they are published: the letter says "only 5 events … at or after
SHX exposure" while `reviewer3_comment4_response.md` says 3 after SHX (the difference is the two
events at t = 0); and the SD of 66 min printed in the current Fig. S14B cannot be reproduced from the
data (34 min). Settle both, here and in E5.]

### C3. Subpopulation structure: withdraw the "cannot be produced" claim — R3 7, 8

**Current (l. 252–259):** "Importantly, the correlation spectrum readout behaves differently from bulk
measures of variability when a population is heterogeneous: a mixture of two subpopulations is
averaged by bulk data, resulting in a loss of structure, but raises the GMP-Cor signal in single cell
data, because the mixture itself generates a coordinated mode separating the two groups (Extended
Data Fig. S6A-B). A reduced correlation signal therefore cannot be produced by subpopulation
structure, and specifically indicates a loss of coordination within cells."

**Suggested replacement:**

> Because GMP-Cor is computed across cells, population structure affects it, and in two opposite
> ways (Extended Data Fig. S6A-C). Two subpopulations that share a gene network but differ in their
> mean expression raise GMP-Cor, because the difference between the groups itself generates a
> coordinated mode (Extended Data Fig. S6A, and an experimental mixture of exponential and early
> VapC cells in Extended Data Fig. S6C). Two subpopulations that are each coordinated but whose genes
> are wired into different modules lower it: in a simulation in which the two populations have
> identical module sizes, strengths and mean expression and differ only in which genes belong to
> which module, GMP-Cor falls from 43.5 and 44.7 in the pure populations to 23.7 in their 50:50
> mixture (Extended Data Fig. S6B). This value remains well above that of an uncoordinated population
> simulated with the same parameters (4.0), so a mixture of two differently wired populations does
> not by itself reach the values we measure in Dis-Arrest. A low GMP-Cor is therefore not, on its own,
> proof of a loss of coordination within cells; we return to this limitation in the Discussion.

The sentence the reviewer quotes (l. 257–259) is removed outright, which is what comment 8 asks for,
and the new simulation is quoted with the numbers of the figure that is being added.

[Numbers from `documents/figure_details/figure_s12_details.md`, panel B, run
`rewired_mixture_umap_20261222_132625`: A 43.5 ± 3.8, B 44.7 ± 1.6, mixture 23.7 ± 2.2, uncoordinated
3.99 ± 0.47. The response letter currently says "by about a third"; the figure's own run gives 46%.
Use one number in both places.]

### C4. The VapC time course: say that the readouts are graded — R3 3, and consistency with D1

**Current (l. 379–384):** "The scRNA-seq data suggests that VapC induction initially triggers a
regulated response during the first few hours, which later degrades into a disrupted growth arrest.
The long lag times during the early VapC time points (Fig. 5I) are not a contradiction to this
conclusion, because VapC accumulates in the cells and creates a long delay even after a short
induction. The lag is therefore bounded from below by the time required for the toxin to be cleared,
independent of the regulatory state."

**Suggested replacement:**

> Gene-gene coordination is therefore maintained during the first hours of VapC induction and lost
> during prolonged induction. The properties that define the disrupted state do not all change at the
> same time. Lag times are already long 2 h after induction (Fig. 5I), when GMP-Cor is still high,
> because VapC accumulates in the cells and delays regrowth even after a short induction; the lag is
> bounded from below by the time required for the toxin to be cleared, independently of the
> regulatory state. A long lag on its own is therefore not sufficient to assign a culture to
> Dis-Arrest. We present the VapC time course as a graded transition between the two states rather
> than a switch between them.

This is the passage the reviewer uses in comment 3 to show that the manuscript contradicts itself.
Saying plainly that the readouts are graded is both true of the data and consistent with D1.

[If Fig. 5H is read as showing intermediate SDS sensitivity at 2 h (normalised OD 0.29–0.48, against
0.76–1.35 for the Reg-Arrest controls and 0.066–0.097 at 24 h;
`scripts/figures/figure5/normalizedOD_at_20h.csv`), add that to the same sentence. It strengthens the
"graded" reading, but only if the authors agree the 2 h bars are not n.s. against the control.]

### C5. One sentence on the external platforms — R5 2.4

**Suggested addition after l. 237 (the summary of GMP-Cor across datasets):**

> GMP-Cor also detects correlations above the scrambled null in data produced by two single-cell
> methods that do not use droplets: PETRI-seq, a split-pool combinatorial-indexing method, and
> MATQ-seq, a plate-based method, which requires a log transform because it does not use unique
> molecular identifiers (Extended Data Fig. S17, Methods).

### C6. Correct the description of the Ma et al. datasets — R5 2.4

**Current (l. 218–221):** "… as well as from datasets in two additional studies of exponentially
growing, untreated bacterial cultures" / "Despite differences in experimental protocols, bacterial
strains, and single-cell technologies, all datasets consistently exhibit deviations from their
scrambled counterparts."

**Suggested replacement of the second sentence:**

> Despite differences in bacterial strains, in library chemistry - targeted probe hybridization in
> ProBac-seq against random-primed reverse transcription in BacDrop - and in sequencing depth, all
> datasets consistently exhibit deviations from their scrambled counterparts.

The reviewer's point is that BacDrop and ProBac-seq share the 10x droplet platform, so "single-cell
technologies" overstates the difference. The non-droplet platforms are covered by C5.

### C7. Describe cluster 0, and say why the UMAP shows two conditions — R5 2.3 (D6)

**Current (l. 156–160, 163–173):** the UMAP is introduced as "the combined dataset from the two growth
arrested conditions", with no reason given, and the marker-gene discussion covers clusters 1 and 2
only.

**Suggested addition at l. 157** (after "…from the two growth arrested conditions - Reg-Arrest and
Dis-Arrest (Fig. 1G-H)"):

> This experiment contains no exponential sample: the sample originally recorded as exponential was
> found to be mislabelled and is reported here as a regulated sample (Methods, Extended Data
> Fig. S3E). The exponential datasets analysed in this study come from the other experiments
> (Fig. 2E, Extended Data Fig. S3).

**Suggested addition at the end of the cluster paragraph (after l. 173):**

> The third cluster (cluster 0) contains both conditions in approximately equal proportions
> (50% Reg-Arrest and 50% Dis-Arrest cells, against 96% and 92% for clusters 1 and 2) and is
> composed of the cells with the fewest detected transcripts, from either condition (median 26 mRNA
> counts per cell, against 131 and 60 in clusters 1 and 2; Extended Data Fig. S19). Computing GMP-Cor
> for each cluster separately, at an equal number of cells and on a shared gene panel, gives 56.5 for
> the Reg-Arrest cluster and 0.0 for the Dis-Arrest cluster, so the difference between the conditions
> is also seen between transcriptionally defined groups of cells. Cluster 0 gives 1.4, but its low
> value cannot be attributed to the mixing of the two conditions, since low detection reduces GMP-Cor
> on its own (see Discussion).

The reviewer asks for the proportions and notes that cluster 0 is never mentioned. The last clause
matters for consistency: the Discussion (D3) tells Reviewer 3 that detection does not account for the
differences between conditions, and this paragraph tells Reviewer 5 that detection is why cluster 0 is
low. Both are true — detection reduces GMP-Cor, but it does not explain condition differences at
matched detection — and both reviewers will read both answers, so the two statements must be phrased
so that they fit together.

---

## D. Discussion

### D1. What GMP-Cor is, and what it is not — R3 6, 8

**Current (l. 416–419):** "GMP-Cor, by contrast, is a single-cell, steady state measure of whether the
gene–gene correlation structure is preserved relative to a scrambled null, long after a perturbation,
and can identify dysregulation also at the sub-population level."

**Suggested replacement:**

> GMP-Cor, by contrast, is a single-cell, steady-state measure of whether the gene-gene correlation
> structure is preserved relative to a scrambled null, long after a perturbation. It reports the
> coordination shared by a substantial fraction of the cells that are sampled, not the state of
> individual cells.

The current clause contradicts the answer to comment 6, which concedes that a subpopulation below
about 1% of cells cannot be resolved.

### D2. Sampling requirements, and what bulk data can and cannot do — R3 8

**Suggested addition after l. 420:**

> GMP-Cor requires many observations of a single condition. For a panel of p genes, the sample
> correlation matrix is informative only when the number of independent observations N is comparable
> to p; otherwise the spectrum is dominated by the spurious correlations described by the
> Marchenko-Pastur law, which is exactly what the scrambled null models. With p ≈ 2,000 genes this
> means observations of the order of 10³ of the same condition, which is why single cells are needed.
> This is a requirement on the number of observations and not on their nature: collections of many
> bulk profiles do reveal coordinated gene sets [Sastry 2019], but they measure covariation across
> conditions or cultures, whereas GMP-Cor measures covariation between cells held in one condition.
> Pooling our own cells into groups and treating each pool as one observation reduces GMP-Cor mainly
> through the loss of observations: in a regulated sample, GMP-Cor falls from 27.0 at single-cell
> resolution to 3.3 in pools of 20 cells, while a control that draws the same number of single cells
> on the same genes falls from 26.0 to 6.6 (Extended Data Fig. S6G).

This replaces the claim the reviewer could not find support for ("single-cell GMP-Cor behaves
oppositely to bulk-level measures"), which also disappears from the Results in C3.

[Numbers: `response_draft_review.md` §1.7, medians over 20 draws per sample. The exponential sample
behaves differently (pooled 32.3 → 0.9 at m = 5, control 32.1 → 6.3); if Extended Data Fig. S6G shows
only the regulated samples, the sentence above is accurate, but be ready for the reviewer to ask for
the other conditions.]

### D3. Sparsity and detection: concede the limitation, then give the evidence — R3 6

**Current (l. 444–452):** "Our analysis was performed on datasets with a typical mean of ∼50−200
detected genes per cell. It is important to note that applying this technique to datasets with
substantially lower gene detection rates may not provide meaningful results. Clearly, in the limit of
very few genes per cells, the ability to detect gene-gene correlations goes down. … Nevertheless, we
do not observe a significant correlation between the gene detection rate and GMP-Cor within the same
experimental technique (Extended Data Fig. S5), meaning that our measure of correlations is not
determined from sequencing depth alone."

**Suggested replacement:**

> Our analysis was performed on datasets in which a cell has, on average, ∼50−200 detected genes from
> a panel of ∼2,000, so that 88-98% of the gene-cell entries are zero. The number of detected genes
> is also unevenly distributed across cells, and the distributions are right-skewed, so the mean is
> not representative of all cells (Extended Data Fig. S5B). This sparsity is the setting GMP-Cor was
> designed for: the index does not require any single gene to be measured well in any single cell,
> but pools weak covariation over the ∼2 × 10⁶ gene pairs of the panel, each estimated across ∼1,000
> cells, and compares the result with a null that preserves each gene's distribution across cells,
> zeros included. Low detection does reduce GMP-Cor, and we do not claim otherwise. What we find is
> that it does not account for the differences we report. Within the starvation experiment, a
> Dis-Arrest and a Reg-Arrest sample with almost the same detection (3.1% and 2.9% of gene-cell
> entries non-zero) give GMP-Cor of 2.5 and 21.9, and across all our datasets GMP-Cor is not
> correlated with the detection rate within one experimental technique (Extended Data Fig. S5A). In
> the VapC experiment the direction of any detection bias is the opposite of the one that would
> produce our result: the 24 h sample has the highest detection of all the disrupted samples (10.1%
> non-zero, against 5.6% at 2 h) and the lowest GMP-Cor (4.7 against 27.8). In the limit of very few
> detected genes per cell, however, the ability to detect gene-gene correlations is lost, and a low
> GMP-Cor in such data should not be interpreted (Extended Data Fig. S17 shows an example, in
> stationary-phase PETRI-seq cells with 11-24 mRNA UMIs per cell).

[One phrase in this passage is inherited from the submitted text and is worth checking: Extended Data
Fig. S5A pools all datasets, including the two BacDrop datasets of Ma et al., so "within one
experimental technique" does not describe the test that is plotted (Spearman r = 0.36, p = 0.19 over
all samples). Either compute the statistic on the ProBac-seq samples alone, or write "across the
datasets analysed here". Reviewer 3's comment 6 is precisely about this figure.]

### D4. Rare subpopulations — R3 6

**Suggested addition immediately after D3:**

> The same property sets the main limitation of GMP-Cor. An eigenvalue rises above the scrambled null
> only when a pattern of covariation is shared by a sufficient number of cells, so a rare
> subpopulation - persisters, for example, which can make up well under 1% of a treated culture -
> cannot be characterized in this way: in a sample of 1,000 cells it contributes at most a few cells,
> and our cell calling, which retains the barcodes with the highest counts, is likely to deplete them
> further. In the conditions studied here this is not a limitation of the comparison, because the
> whole culture is exposed to the same treatment and GMP-Cor reports the coordination of that
> population. Measuring coordination inside a rare subpopulation would require substantially more
> cells, or prior enrichment of those cells, for example by sorting on a reporter or on regrowth.

### D5. Zeros, dropout, and what the null does — R3 7

**Suggested addition after D4:**

> A zero in a single cell cannot be assigned to the absence of a transcript or to a failure to detect
> it, and neither our analysis nor, to our knowledge, any method applicable to data of this depth can
> make that distinction. GMP-Cor does not attempt it: counts are normalized per cell and standardized
> per gene, zeros enter the correlation matrix as observed values, and no imputation is performed,
> which would add structure we do not control. The scrambled null is built by permuting each gene's
> values across cells, so it preserves each gene's distribution and its fraction of zeros and removes
> only the covariation between genes. This prevents sparsity from being read as signal, but it does
> not remove the effect of dropout: our simulations show that dropout lowers GMP-Cor, as expected,
> since undetected transcripts weaken every pairwise correlation. The residual effect is a loss of
> sensitivity shared by all conditions measured on the same platform, and, as shown above, it does
> not account for the differences between our conditions.

### D6. Correlation is a proxy for regulation — R3 a, d

**Suggested addition (same part of the Discussion):**

> GMP-Cor measures transcriptional coordination, which we use as a proxy for regulatory function;
> the two are not equivalent. A reduction in GMP-Cor shows that the expression of a gene has become
> less predictable from the expression of other genes, but not which regulatory links are affected,
> and we did not validate individual interactions. The leading correlation modes do carry
> interpretable biology - they are enriched for translation-related genes in all conditions, for
> motility and nucleotide biosynthesis in exponential cells, and in exponentially growing cells the
> leading mode separates ribosomal-protein genes from RpoS-dependent stress genes, which carry
> opposite loadings (Supp. note 3, Extended Data Fig. S18) - but the same programs appear in
> Reg-Arrest and in Dis-Arrest, so they do not identify which interactions are lost. Mapping
> correlated gene pairs onto curated regulatory networks, and asking whether pairs with a known
> regulatory link lose correlation preferentially in Dis-Arrest, together with targeted deletions of
> hub regulators followed by single-cell measurements of their targets, would test this directly.

### D7. Generality, and what the two conditions have in common — R3 4.3 (D4)

**Current (l. 472–487):** "The Dis-Arrest conditions studied here are fundamentally different in the
way they disrupt cellular growth (SHX-induced starvation and VapC-induced tRNA cleavage), and differ
in the pathways they activate. … In other words, Dis-Arrest is not a single phenotype, not even a
defined "state", but rather a cellular condition that exhibits dysregulation across different
treatments."

**Suggested replacement of the first sentence and of the "in other words" sentence; keep the
intervening text on the pathways, the RpoS regulon and the shared stress response unchanged:**

> First sentence (l. 472–474):
>
> > The two conditions in which we measured a loss of correlation both interfere with tRNA function,
> > and therefore with translation, although by different mechanisms, in different strains, and with
> > different transcriptional consequences (SHX-induced serine starvation in a relaxed-stringent
> > strain, and VapC-induced cleavage of initiator tRNA in a wild-type strain).
>
> "In other words" sentence (l. 483–484):
>
> > Dis-Arrest is therefore not a single expression program: the two inducers activate different
> > pathways, and what they share is the reduction of gene-gene coordination. Whether this reduction
> > also follows other routes into growth-arrest, including the routes bacteria meet outside the
> > laboratory, remains to be measured. States previously classified as disrupted on physiological
> > grounds include stresses unrelated to translation, such as sodium azide [1], but GMP-Cor has not
> > been measured for them.

Add, at the end of the same paragraph:

> The VapC time course bears on this directly: both time points inhibit translation by the same
> mechanism, yet GMP-Cor is high at 2 h and low at 24 h, so interference with translation is not by
> itself sufficient to reduce gene-gene coordination. We cannot exclude that prolonged interference
> with translation is what produces the loss in both of our conditions, and we treat this as an open
> question rather than as evidence of generality.

### D8. The limitations paragraph — R3 4.1, 4.4, 4.5, 2, 3

**Suggested new paragraph, placed before the final paragraph of the Discussion:**

> Several limitations of the design should be stated explicitly. First, we did not test abrupt
> nutrient removal, which in batch culture is the natural counterpart of the gradual depletion used
> here for Reg-Arrest; given that *E. coli* has dedicated regulation for sudden nutrient loss
> [Hengge 2011, Gervais 2026], we would expect it to produce a regulated arrest with a high GMP-Cor,
> and either outcome would be informative. Second, both conditions in which GMP-Cor was measured
> interfere with translation, as discussed above. Third, we did not measure the transcriptome of a
> strain with an intact stringent response exposed to SHX, nor of gradual SHX exposure in the same
> background. Showing that the relaxed-stringent strain undergoes Reg-Arrest under other conditions
> establishes that the relA1 spoT1 mutations are not sufficient to produce Dis-Arrest; it does not
> establish that they do not contribute to the loss of correlation after SHX exposure, and they very
> likely do, since they remove the regulatory program that would otherwise organize the response to
> this stress. The bulk RNA-seq comparison of Reg-Arrest with and without SHX shows that SHX does not
> itself produce the disrupted phenotype in cells that are already arrested; it is a comparison
> between bulk expression profiles and does not address gene-gene correlation. Finally, our framework
> classifies the state that is reached; it does not predict which perturbation, in which genetic
> background, will overwhelm the regulatory network, and we have not attempted to establish that.

This paragraph is the substance of the reviewer's Option 2. It also answers the question in comment 2
("what distinguishes an acute stress that activates a regulated response from one that overwhelms the
network?") by saying plainly that our data do not answer it.

### D9. The arrest kinetics as an observation, with its caveat — R3 4.2, 5

**Suggested addition to the paragraph that discusses the disrupted phenotype (or at the end of D8):**

> The kinetics of the SHX arrest are consistent with this picture but do not establish it. Division
> stops within 40 min while elongation continues in some cells for up to 220 min, and the cells
> arrest at the size of exponentially growing cells rather than completing the reductive divisions of
> a regulated entry into stationary phase (Extended Data Fig. S13A,C, Extended Data Fig. S14). An
> alternative reading is that SHX blocks protein synthesis and thereby prevents reductive division
> regardless of the regulatory state, and the present data do not separate the two.

The letter currently presents the slow, heterogeneous elongation arrest as "a hint that the cells are
indeed dysregulated". Keeping that interpretation in the manuscript without this caveat re-introduces
exactly the inference from kinetics to regulatory failure that comments 2 and 3 object to.

### D10. Two small consistency fixes — D2

- **l. 489:** "The dysregulation that we observe in Dis-Arrest cells can be understood in two
  conceptually different frameworks for the dynamics of cells under acute stress." → delete "under
  acute stress".
- **l. 502–503:** "our results suggest that tolerance and persistence can result from dysregulation
  under acute stress leading to Dis-Arrest, prior to a lethal antibiotic treatment such as ampicillin"
  → "our results suggest that tolerance and persistence can accompany the dysregulation of Dis-Arrest,
  established before a lethal antibiotic treatment such as ampicillin is applied".
- **l. 409–410:** "we show that the antibiotic tolerance associated with Dis-Arrest is governed by
  dysregulation" → "we show that the antibiotic tolerance associated with Dis-Arrest is accompanied by
  dysregulation". We measure an association in two conditions; "governed by" asserts a causal
  relation that the design cannot support, and it is the first claim a reviewer applying Option 2
  will test.

### D11. One sentence that is worth adding — R3 3, 4.5

**Suggested addition after the VapC discussion:**

> The VapC experiment also provides a test of the index that was not circular: a low GMP-Cor at 24 h
> of induction led us to expect the other properties of the disrupted state in those cells, and we
> then measured a markedly increased sensitivity to 1% SDS and a cell size about twice that of the
> regulated control (Fig. 5H, Extended Data Fig. S13A). The correlation measurement came first, in a
> condition that had not previously been classified.

The reviewer's central worry in comments 1–3 is that the classification is defined by the outcomes it
then explains. This is the one place in the manuscript where the order is the other way round. The
Results already say it in passing (l. 389–391: "The low GMP-Cor value … suggested that these cells
would be at Dis-Arrest and therefore be susceptible…"), but the Discussion never draws the
consequence, and the response letter does not use it at all.

---

## E. Figure legends

### E1. Fig. 1 — abbreviations, panel order, fixation — R5 minor 1; R3 b, e (D5)

- Define in the legend: Reg-Arrest (regulated growth-arrest), Dis-Arrest (disrupted growth-arrest),
  SHX (serine hydroxamate), AMP (ampicillin), OD, UMI (unique molecular identifier), UMAP (uniform
  manifold approximation and projection). Check the panel artwork as well as the legend: "AMP
  tolerance", "AMP sensitivity" and "AMP persistence" are drawn inside Fig. 1A. Apply the same check
  to Figs. 2–5.
- Panel A: describe the top panel (Reg-Arrest) before the bottom panel.
- Panel A, remove the entry-route wording (D2): "acute stress leading to Dis-Arrest" → "SHX exposure
  from exponential growth, leading to Dis-Arrest".
- Panel F, add:

  > Cells were fixed with 1% formaldehyde at the time of sampling and permeabilized before probe
  > hybridization and droplet encapsulation, so the transcript counts reflect the state of the culture
  > at the time of sampling (Methods).

[Methods l. 603–605 say "collected 1 ml from each culture following fixation" and then 30 min at room
temperature. Confirm that "at the time of sampling" is accurate before using it.]

### E2. The kill curves, moved to Extended Data — R3 c (D5)

**Current legend (Fig. 1C):** "Kill curve of Reg-Arrest and Dis-Arrest bacteria treated with
ampicillin during the recovery phase (reproduced from Rotem et. al[2])."

**Suggested replacement legend:**

> **(A)** Empirical lag-time distributions of cells diluted and regrown from exponential phase (top)
> or following SHX exposure (bottom), reproduced from Kaplan et al. [1]. The shaded area marks the
> duration of antibiotic treatment; cells whose lag exceeds it evade the antibiotic and regrow,
> producing antibiotic persistence. **(B)** Survival under ampicillin of Reg-Arrest and Dis-Arrest
> cultures after dilution into fresh medium, that is, during regrowth from growth-arrest and not
> after removal of the antibiotic, reproduced from Rotem et al. [2]. Reg-Arrest cells resume growth
> rapidly and uniformly (Fig. 1E) and are therefore killed, falling below the detection limit of 10⁻⁵
> with no second phase. Dis-Arrest cells have long and broadly distributed lag times, so a fraction
> of them is still arrested while the antibiotic is present, which gives biphasic killing. Both
> states are tolerant to ampicillin while they remain arrested [2]; the difference appears during
> recovery.

The last two sentences are what the reviewer asked for: as published, the panel reads as though
regulated cells were not protected at all, which contradicts ref. [2].

### E3. Fig. 5B — make the legend and the Methods agree — R3 c

The legend says cells were "diluted into fresh medium containing ampicillin"; Methods l. 781–785 say
they were diluted and incubated for 2 h before ampicillin was added. The workbook behind the panel
(`kill curves/20260719_VIGA24h_TolwoATC_Prep.xlsx`, sheet "Prep") lists wash → 1:50 dilution → T0
sample → add ampicillin, which supports the legend.

**Suggested legend sentence, once the protocol is confirmed:**

> Cultures were washed and diluted 1:50 into fresh medium, ampicillin was added to 100 µg/ml at
> [dilution / 2 h after dilution], and viable counts were determined at the indicated times (Methods).

[One of the two documents is wrong. Confirm with the person who ran the experiment and correct both.]

### E4. Fig. 5C,D and Fig. 5I — R5 minor 4, 5

- Add "UMAP 1" and "UMAP 2" axis labels to Fig. 5C,D (and to Fig. 1G,H, which have the same problem).
- Fig. 5I, replacing the 3D histograms with CCDFs, as the letter promises:

  > **(I)** Complementary cumulative distribution functions of the lag times of exponential (Exp),
  > Reg-Arrest and VapC-induced cultures after short (240 min) and long (1,400 min) induction. Lag
  > times are given relative to the median lag of the exponential control of the same experiment
  > (Methods). Blue: exponential and Reg-Arrest; red: VapC induction.

[`figure5.py` currently calls `panel_I_3d`; a 2D violin version also exists. The letter promises
CCDFs, which match the other lag-time panels in the paper (Fig. 1E, Extended Data Fig. S16A). State
the median subtraction in the legend, as above, or remove it.]

### E5. Extended Data Fig. S14 — R3 5

**Current legend:** "(B) Distribution of times when single-cells stopped elongating after exposure to
SHX (n = 155, median=40min, SD=66min). (C) Distribution of division times. Of all n = 234 evaluable
cell tracks, 155 halted within the analysis window, 62 divisions were recorded (all up to and within
40 minutes of SHX addition), and 17 were ambiguous (did not divide but did not pass the criterion for
elongation arrest). No track showed clear growth or division in the analysis window after t = 40min."

**Suggested replacement:**

> **(A)** Kymograph of a representative mother-machine trench. SHX is added at t = 0 (red dashed
> line); green lines track lineages and divisions. **(B)** Times from SHX addition to elongation
> arrest (n = 155 cells with an assigned arrest time): median 40 min, mean 52 min, SD 34 min, 95th
> percentile 133 min, range 0-220 min. **(C)** Times of validated division events (n = 62); five
> occurred at or after SHX addition and none later than 40 min. Of the 172 cells followed after SHX
> addition, none grew over the scoring window (each increased in length by less than 18%, against a
> median gain of about 80% over a window of the same duration before SHX addition). An arrest time
> could be assigned to 155 of them; for the remaining 17 the length trace was too noisy to satisfy
> the arrest-time criterion, although these cells did not grow. Late arrest times reflect slow
> residual elongation rather than continued growth. **(D)** Cumulative fraction of cells that have
> stopped dividing and that have stopped elongating; the band shows the range obtained by placing the
> 17 cells without an assigned arrest time at the beginning or at the end of the scoring window.

Also remove "cells abruptly arrest growth" from the panel A legend (D2).

[Three corrections are needed here before anything is published: the SD (66 min cannot be reproduced;
the data give 34 min), the "234 evaluable cell tracks" (that figure adds 62 division events to 172
tracks), and the description of the 17 cells as "ambiguous" (they are arrested cells without an
assigned arrest time). Panel D needs `figure_s7.py` to be extended.]

### E6. Extended Data Fig. S6 — new panels — R3 7, 8; R5 2.3

The extended legend drafted in `documents/figure_details/figure_s12_details.md` covers the new panels
B (rewired mixture), E (extended subsampling on Ma et al.) and G (pseudobulk). Two points to carry
into the final legend, because the Results and the Discussion now rely on them:

- panel B: state that the two populations have identical module sizes, strengths and gene means and
  differ only in gene-to-module assignment, and that they overlap in the UMAP (69% of a cell's 15
  nearest neighbours come from its own population, against 99.7% in panel A);
- panel E: state that the CV between draws falls below 10% at about 1,000 cells while GMP-Cor keeps
  rising with cell number, so values are comparable only between matrices of matched dimensions.

### E7. The new supplementary figures, and their numbering

The response letter already promises Extended Data Fig. S17 (platforms) and S19 (clusters). The
eigenvector figure and the moved kill curves still need numbers. Suggested assignment, to be applied
consistently in the text, the legends and the letter: **S17** platforms, **S18** eigenvector, **S19**
clusters, **S20** the panels moved out of Fig. 1. Draft legends exist in
`documents/figure_details/figure_s_platforms_details.md` and `figure_s_clusters_details.md`.

For the cluster figure, the sentence that belongs in the legend and in the letter:

> GMP-Cor was computed on 800 cells and a shared panel of 1,380 genes for each cluster (median of 10
> random draws): 56.5 for cluster 1 (96% Reg-Arrest), 0.0 for cluster 2 (92% Dis-Arrest) and 1.4 for
> cluster 0, which contains the two conditions in equal proportion. Cluster 0 also contains the cells
> with the fewest counts (median 26 mRNA counts per cell, against 131 and 60 in clusters 1 and 2), so
> its low value cannot be attributed to the mixing of conditions.

[The per-cluster values quoted in the response letter (56.5 / 0 / 1.7, and "Reg-Arrest cells gave
higher values than Dis-Arrest cells within cluster 0, median 3.8 vs 0.8") come from an older run that
included `sample_2b`. Use the figure's numbers in both places, and drop the within-cluster-0
comparison: at matched counts per cell it reverses (`response_draft_review.md`, R5 2.3).]

---

## F. Methods

### F1. The strain and its contribution — R3 4.4 (D4)

**Current (l. 549–554):** "This relaxed stringent response is what makes the arrest induced by SHX
disruptive. Importantly, the genetic background is not the source of the phenotype - the same strain
administered SHX gradually, or allowed to enter stationary phase naturally, produces a regulated
arrest with narrow lag-time distributions[1] (Extended Data Fig. S16). Furthermore, Dis-Arrest can
equally be produced by stresses unrelated to the stringent response, such as chloramphenicol or
sodium azide [1]."

**Suggested replacement:**

> The relaxed stringent response is part of the perturbation: SHX blocks seryl-tRNA charging in a
> strain that cannot mount the (p)ppGpp-mediated response to it. The same strain enters a regulated
> arrest when nutrients are depleted gradually, or when SHX is administered gradually or added after
> entry into stationary phase [1] (Extended Data Fig. S16), so the relA1 spoT1 mutations are not
> sufficient to produce Dis-Arrest; their contribution to the loss of correlation after SHX exposure
> cannot be separated from that of SHX without transcriptomes from a strain with an intact stringent
> response (see Discussion). Growth-arrest with the hallmarks of Dis-Arrest has also been reported for
> stresses unrelated to the stringent response, such as chloramphenicol or sodium azide [1], for which
> gene-gene correlations have not been measured.

[The manuscript describes KLYR as relA1 spoT1 (relaxed stringent response); the first-round response
described it as ΔrelA ΔspoT (ppGpp⁰). These are different genotypes. Settle which is correct and use
it everywhere — the reviewer is now reading the strain carefully.]

### F2. Reg-Arrest timing — R5 minor 2

**Current (l. 557–560):** "To achieve Reg-Arrest, cultures were allowed to grow in the same conditions
followed by a natural depletion of nutrients. Reg-Arrest samples were collected 24 h after entry into
stationary phase, defined at OD600 ≈ 0.65, ∼24 h after inoculation."

**Suggested replacement (option A, matching the Fig. 1D legend "collected after 24 hours in
growth-arrest"):**

> To achieve Reg-Arrest, cultures were grown in the same conditions and allowed to deplete nutrients
> naturally. They reached stationary phase (OD600 ≈ 0.65) about 24 h after inoculation and were kept
> in stationary phase for a further 24 h, so that Reg-Arrest samples were collected about 48 h after
> inoculation, in the same vessel and volume as the other RNA-seq cultures (see above).

[Option B, if the samples were in fact taken 24 h after inoculation: "Cultures reached stationary
phase within 24 h of inoculation and were sampled 24 h after inoculation." Pick one from the lab
record and make the Methods, the Fig. 1D legend and the Fig. 5B control agree.]

### F3. Cell calling, gene selection and comparability — R5 2.3

**Current (l. 637–647):** the paragraph describing a single UMI threshold per condition, 1,000 random
barcodes and the top 2,000 genes by Fano factor.

**Suggested addition at the end of that paragraph:**

> The thresholds used for each dataset, together with the resulting number of cells, genes, UMIs and
> detected genes per cell, are given in Supplementary Table SX. The VapC datasets were filtered to the
> 900 highest-count cells and 1,800 genes, and the external datasets were filtered as described in
> their source publications or as stated in the table, so the exact thresholds differ between
> experiments; all comparisons in this study are made between matrices of matched dimensions.
> Sub-sampling an external dataset of 9,037 cells shows that about 1,000 cells are sufficient for a
> reproducible GMP-Cor (coefficient of variation between draws below 10% from about 1,000 cells) but
> that the value itself keeps increasing with the number of cells, because the noise threshold set by
> the largest scrambled eigenvalue decreases as the ratio of cells to genes grows (Extended Data
> Fig. S6E).

The Methods currently describe one procedure for all samples; the overview table the reviewer asked
for shows that this is true only approximately
(`documents/second_revision/analyses/dataset_overview_table.md`). The discrepancy will be visible as
soon as the table is supplied, so the Methods should say it first.

### F4. The plasmid-derived probes — R5 minor 3

**Current (l. 647–649):** "For the analysis we omit the 16S rRNA probe that was introduced for cell
calling as well as plasmid integrated genes to avoid the noise related to copy number."

**Suggested replacement:**

> Probes against the plasmid-borne reporter genes were included in the libraries as a positive control
> for the method, using genes with a known, high expression level. They were omitted from the
> correlation analysis because their expression depends on plasmid copy number and on induction rather
> than on chromosomal regulation; including them raises GMP-Cor similarly in all conditions and does
> not change any conclusion. The genes omitted are mCherry and kanR in the KLYR datasets and ampR, GFP
> and lacI in the VapC MG1655 datasets, together with the 16S rRNA probe that was introduced for cell
> calling.

**Suggested addition, as a note in the Methods or in the legend of Extended Data Fig. S3:**

> The script that removed these probes matched gene names case-sensitively, and in one dataset (the
> exponential sample of the VapC experiment) the names were in lower case, so the three plasmid genes
> were retained in the version first submitted. GMP-Cor for this sample, recomputed after removing
> them, is 24.8 instead of 32.7; it remains well above the highest Dis-Arrest value and within the
> range of the regulated samples, and no conclusion is affected.

[Memory note `expira-reporter-genes`: only `Expira_biorep_t0A` is affected, and only *ampr*, *laci*
and *gfp*. `kanr`, `mcherry` and `tetr` stay in the other matrices by the authors' decision. Make sure
the Methods sentence above does not read as though they had been removed everywhere.]

### F5. The mislabelled sample — R5 2.3 (D6)

**Suggested addition to the Methods, where the datasets are described:**

> One sample of the starvation experiment was originally recorded as exponential. Its transcriptome
> does not resemble exponential growth and matches a regulated growth-arrest, and our laboratory
> records indicate that the label was assigned incorrectly when the samples were transferred between
> the two laboratories. We therefore report it as a regulated sample (Reg-Arrest 1, Extended Data
> Fig. S3E) and do not use it as an exponential control. Its cells are not displayed in Fig. 1G,H and
> are excluded from the per-cluster analysis of Extended Data Fig. S19. Excluding it from the
> regulated-versus-disrupted comparison of Fig. 3E changes the p-value of the Mann-Whitney U test from
> 3 × 10⁻⁴ to 6 × 10⁻⁴.

[Two things to settle. (i) Was it a switch or a single mislabel? If two labels were switched, the
reviewer will ask which sample received the exponential label; the repository does not record an
answer, and the wording above deliberately says "assigned incorrectly". (ii) The UMAP embedding and
the Leiden clustering were computed with these cells present even though they are not drawn
(`figure1.py` drops batch "exp" at plotting time). "Excluded from the UMAP", as the letter currently
says, is accurate for the plot only. Either recompute the embedding without the sample or use the
wording above.]

### F6. Methods for the external platforms — R5 2.4

Add the MATQ-seq and PETRI-seq processing paragraph drafted in
`documents/second_revision/responses/reviewer5_comment2_4_platforms_response.md` (GEO accessions,
the 800-gene panel, the log transform, the second null model and the cell-quality regression). The
one sentence that must appear, because the figure shows all platforms in one panel:

> Absolute GMP-Cor values are not comparable between platforms, which differ in the number of cells
> and genes, in sequencing depth and in whether counts are UMIs or reads; the platform comparison
> shows whether a correlation signal is detected, not which platform or species is more coordinated.

### F7. Interval-censored arrest times — R3 5

**Current (l. 841):** "Halt times are reported for cells classified as halted."

**Suggested replacement:**

> Halt times are reported for cells classified as halted. Of the 172 cells followed after SHX
> addition, all were classified as halted; 155 satisfied the halt-time criterion and the remaining 17
> did not, because their length trace was too noisy, and they are treated as interval-censored between
> drug addition and the end of the scoring window in the cumulative curves of Extended Data Fig. S14D.
> Of 405 putative divisions, 62 passed all validation tests.

### F8. Statistics — composition of the Fig. 3E groups

**Suggested addition to "Statistical analysis and tests":**

> The regulated and disrupted groups of Fig. 3E comprise the datasets of this study listed in
> Extended Data Fig. S3; the exponential datasets of Ma et al. and the full McNulty et al. dataset are
> shown in Extended Data Fig. S3 and Fig. 2 but are not included in the comparison, because their
> matrix dimensions and sequencing depth differ from ours.

[`figure3.py` excludes `adam_matrix_filtered`, `deb_Ec` and `deb_KP`, leaving 8 regulated and 7
disrupted samples. The exclusion is currently not stated anywhere. With the corrected Expira value the
regulated median becomes 26.3 (it was 28.9); the disrupted median is unchanged at 3.0. Check the
median reference lines in Fig. 3E and Extended Data Fig. S4A, and the statement in Supp. Note 2 that
the median regulated dataset corresponds to χ ≈ 0.85.]

---

## G. Global consistency checks

**G1. One definition of Dis-Arrest, in one place.** After B2, C1, C4 and D7, the words "acute",
"abrupt" and "uncontrolled" should not appear as properties of the arrested state anywhere, including
the figure legends (Fig. 1A, Fig. 1D, Extended Data Fig. S14A) and the Methods. "Abrupt" remains
correct for the protocol ("abrupt exposure to SHX"). A single pass over the PDF for these three words
is the fastest way to check it.

**G2. Do not let the response letter and the manuscript take different positions.** The letter's
answer to comment 4.1 still says the stress must overwhelm the network "either by being too abrupt or
by being too disruptive", and that for KLYR "we consider the timescale to be the main reason for the
entry into Dis-Arrest". That is the position comments 2 and 3 reject, and it contradicts B2 and C1. It
should be rewritten in the letter at the same time as the manuscript.

**G3. Numbers that appear in more than one place.** Each of these is currently quoted with two
different values. Fix the source once and propagate:

| Quantity | Values in circulation | Source of record |
|---|---|---|
| Expira / Exponential 1 GMP-Cor | 32.7 (submitted figures, older tables) and 24.8 | `results/data_metrics/data_metrics.csv` |
| Rewired mixture reduction | "about a third" (letter) and 46% (figure) | `figure_s12_details.md`, panel B |
| Cluster GMP-Cor | 56.5 / 0 / 1.4 (figure) and 56.5 / 0 / 1.7 (letter) | `figure_s_clusters_details.md` |
| Elongation arrest SD | 66 min (Fig. S14B) and 34 min (data) | `microscopy/true_events.csv` |
| Divisions at or after SHX | 3 (comment 4 draft) and 5 (comment 5 draft, letter) | `microscopy/true_events.csv` |
| Cells still elongating at 40 min | 46% (of 155) and 42–52% (of 172) | use the 172 denominator everywhere |
| Pseudobulk table | with and without `sample_2b` | `response_draft_review.md` §1.7 |

**G4. Sample names.** The same datasets are called "Regulated", "Reg-Arrest 1", "Exponential 1" and
"Expira" in `ev_data/titles.xlsx`, the overview table, the figures and the drafts. Fix one naming
scheme and use it in Extended Data Fig. S3, the overview table, the per-cell detection figure and the
response letter.

**G5. Figure renumbering.** Moving Figs. 1B,C out of Fig. 1 (D5) reletters Fig. 1D–H to 1B–F. Every
call-out changes: l. 119 (1D), 151 (1F), 156–160 (1G,H), 528 (1A), the Methods (l. 611, Fig. 1F), and
the abbreviations item in the letter. Do this last, in one pass.

**G6. Supp. Note 3 and the eigenvector figure.** D6 quotes the leading-mode result and the
ribosome-versus-RpoS axis from Supp. Note 3. The note's own conclusion is that the eigenvectors do
*not* separate regulated from disrupted samples. Keep that sentence in the note and do not let the new
Discussion paragraph or the new figure imply otherwise.

**G7. What the letter promises must exist in the text.** Reviewer 3 asked for a substantial rewrite
and will look for it. For each place where the letter says "we have revised", paste the new sentences
into the letter itself: the definition in the Introduction (B2), the SHX description (C1), the
subpopulation passage (C3), the sparsity and dropout paragraphs (D3–D5), and the limitations
paragraph (D8). Quoting the text is also the quickest way to find out whether two answers have drifted
apart.

---

## H. Items that still need data or a decision

These are the places where text cannot be finalized from what is in the repository.

1. **The ampicillin protocol of Fig. 5B** (E3): the legend and the Methods disagree.
2. **The SD of 66 min and the number of post-SHX divisions** (C2, E5).
3. **Gradual SHX in KLYR** (C1, F1): confirm that ref. [1] reports it and that Extended Data Fig. S16
   shows it; if not, the clause must go from three places.
4. **The strain genotype**, relA1 spoT1 against ΔrelA ΔspoT (F1).
5. **The mislabelled sample**: switch or single mislabel, and whether the published Fig. 1G,H
   embedding includes its cells (F5).
6. **The Reg-Arrest sampling time**, 24 h or 48 h after inoculation (F2).
7. **The five missing UMI cutoffs** in the dataset overview table (`todo-missing-umi-cutoffs`), which
   F3 refers to.
8. **Whether to run the extended rewired-mixture sweep** before submission. The pilot
   (`documents/second_revision/analyses/rewired_mixture_simulation.md`) is explicitly marked "do not
   quote"; C3 and D4 are written so that they rely only on the single run that is in the figure. If
   the sweep is finished, C3 can be strengthened with the number of differently wired subpopulations
   needed to reach the Dis-Arrest range, which is what comment 8 actually asks.
9. **"Both states are tolerant while arrested"** (E2): this is the reviewer's reading of Fig. 1C of
   Rotem et al. [2]. Verify it against that paper before putting it in our legend — it is the
   sentence that resolves his objection, so it has to be right.
10. **The fate of the first-round statements that are now reversed**: the arrest was described as
   "abrupt and near-synchronous", and the MG1655 data in Fig. S16B were offered as a stringent-response
   control. Both are withdrawn in this revision. Say so in one sentence in the letter rather than
   leaving the reviewer to find it; he has already found one of them.
