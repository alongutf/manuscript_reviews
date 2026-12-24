# Replacement paragraphs for the five weak answers

Draft of 2026-12-23. Each section gives the text to paste, where it goes, why the current
text is weak, and the source of every number. Nothing here has been put into the .docx.

Sources used throughout:
- `results/data_metrics/data_metrics.csv` (column `sum_denoised_ev`, `fraction_non-zero`)
- `scripts/figures/figure5/normalizedOD_at_20h.csv` (SDS), `CTRLt0/CTRLt1400/VAPCt240/VAPCt1400.csv` (lag)
- `documents/figure_details/figure_s12_details.md` (panel B), `figure_s_clusters_details.md`
- `documents/first_revision/analyses/gmp_cor_provenance_analysis.md` (run `reg_n1000_20260719_185739`)

---

## 1. The definition of Dis-Arrest against the VapC time course

**Where:** add to the answer to comment 2, after the paragraph beginning "On the reviewer's
question". It also covers comment 3.

**Why:** the letter defines Dis-Arrest by long lag, impaired membrane and low GMP-Cor. VapC
cells at 2 h already have the longest lag in the study and are already SDS-sensitive, yet the
manuscript calls them regulated. A reviewer who checks Fig. 5G,H,I against the definition
finds that the three readouts do not agree at 2 h.

> The three readouts do not switch together, and we now say so. In the VapC time course, lag
> times are already long 2 h after induction (median 405 min, against 136 min for the
> Reg-Arrest control) and sensitivity to 1% SDS is already intermediate (normalised OD
> 0.29–0.48, against 0.76–1.35 for the Reg-Arrest controls and 0.066–0.097 at 24 h), while
> GMP-Cor is still
> high (27.8, against 4.7 at 24 h). A long lag on its own is therefore not sufficient to
> classify a culture as disrupted: here it is bounded from below by the time needed to clear
> the toxin, independent of the regulatory state. We define the disrupted state by the joint
> occurrence of these properties and we present the VapC time course as a graded transition
> rather than a switch between two discrete states.

**Decide first:** this concedes that one of your three defining readouts is not diagnostic on
its own. The alternative is to keep lag in the definition and explain the 2 h value by toxin
clearance, as the manuscript already does at lines 380–384. The paragraph above is the safer
version, because the reviewer can compute the comparison from Fig. 5 either way.

---

## 2. Low counts: one consistent position

**Where:** replaces the cluster-0 explanation in the answer to Reviewer 5, comment 2.3, and the
sparsity bullet in the answer to comment 6.

**Why:** the letter tells Reviewer 3 that sparsity does not set GMP-Cor and tells Reviewer 5
that cluster 0 is low because of low counts. Both reviewers see both answers.

**For Reviewer 5, 2.3:**

> Cluster 0 holds the cells with the fewest counts from both conditions (median 26 mRNA counts
> per cell, against 131 in cluster 1 and 60 in cluster 2) and has a GMP-Cor of 1.4. Low counts
> reduce GMP-Cor, so we cannot separate the effect of the low counts from the effect of mixing
> two conditions in this cluster, and we do not draw a conclusion from its value. The
> comparison that is not confounded in this way is given in the Discussion: conditions with
> matched detection still differ in GMP-Cor.

**For comment 6, replacing "we have shown that sparsity does not set GMP-Cor":**

> Low detection does reduce GMP-Cor, and we do not claim otherwise. What we show is that it
> does not account for the differences between our conditions. Two comparisons make this point.
> Within the starvation experiment, samples 13a and 13b have almost the same detection (3.1%
> and 2.9% of gene-cell entries non-zero, median 36 and 35 genes per cell) and GMP-Cor of 2.5
> and 21.9. When we re-selected cells so that detection was matched across conditions
> (62–68 genes per cell, n ≈ 900–1,000), GMP-Cor was 2.7 for the disrupted samples and 25.2 for
> the regulated ones. In the VapC experiment the direction of any detection bias is the wrong
> way round: the 24 h sample has the highest detection of all disrupted samples (10.1% non-zero,
> median 177 genes per cell, against 5.6% and 93 genes at 2 h) and the lowest GMP-Cor
> (4.7 against 27.8).

**Caveat to keep in mind:** in the detection-matched run the regulated samples are still about
1.6× deeper in mRNA counts (138 and 128, against 89 and 81). Write "detection-matched", never
"depth-matched". Source: `gmp_cor_provenance_analysis.md`, section 7.

---

## 3. The label switch

**Where:** replaces the explanation in the answer to Reviewer 5, comment 2.3.

**Why:** the current text says the label "was switched", then that it cannot be labelled with
confidence. If two labels were switched, the reviewer will ask which sample received the
exponential label. The repository does not record an answer.

> This sample was labelled exponential, but its transcriptome does not resemble exponential
> growth and fits regulated growth arrest. Our laboratory records indicate that its label was
> assigned incorrectly when samples were transferred between the two laboratories. We therefore
> treat it as regulated, and we do not use it as a replicate of a specific condition. It is
> included in Fig. 1G,H, where it contributes to the UMAP embedding and the clustering, and it
> is excluded from the per-cluster GMP-Cor values in Fig. S19. Excluding it from the regulated
> versus disrupted comparison in Fig. 3E changes the p-value of the Mann-Whitney U test from
> 3 × 10⁻⁴ to 6 × 10⁻⁴. [We re-checked the labels of all samples in this experiment against the
> laboratory records.]

**Two things to settle before using this.**

1. **Was it a switch or a mislabel?** If a switch, name what happened to the other sample. If
   the records only show that this one is wrong, drop the word "switched" and say the label
   was assigned incorrectly, as above.
2. **Fig. 1G,H.** The clusters were computed with this sample, so the current letter's "we
   excluded it from the UMAP" is not accurate. Decide whether it is drawn in the published
   panel; the sentence above assumes it is. The figure files still label it "Regulated" while
   the overview table calls it "Reg-Arrest 1" — make the two agree.
3. The bracketed last sentence goes in only if you actually re-checked.

---

## 4. Zeros and dropout

**Where:** replaces the second and third numbered points in the answer to comment 7.

**Why:** the present text says that subtracting the scrambled spectrum "should cancel" the
effect of dropout, and then says that dropout suppresses GMP-Cor. Both cannot hold, and the
scrambled spectrum is used as a threshold rather than subtracted.

> The scrambled null is built from the same matrix, so it carries the same zeros and the same
> per-gene distributions, and it sets the threshold above which an eigenvalue is counted as
> signal. This does not remove the effect of dropout. Our simulations show that dropout lowers
> GMP-Cor, as expected: undetected transcripts weaken every pairwise correlation. What the null
> does is prevent sparsity from being read as signal, since a sparse matrix with no correlation
> structure produces no eigenvalues above it. The residual effect of dropout is a loss of
> sensitivity that applies to all conditions measured on the same platform, and the comparison
> at matched detection quoted in our answer to comment 6 shows that it does not account for the
> differences we report.

---

## 5. Differently wired subpopulations

**Where:** replaces the paragraph in the answer to comment 8 that begins "Mixing two differently
wired".

**Why:** the present text argues that such a mixture could not be identified in experimental
data, which is an argument against the authors: it means the possibility cannot be excluded in
the Dis-Arrest samples either. It also quotes "about a third", while the figure's own run gives
46%, and it states the two populations were "drawn independently", while in the figure they
share modules and gene means.

> Mixing two populations that are coordinated but wired differently lowers GMP-Cor, as the
> reviewer predicted. In the simulation we have added as Extended Data Fig. S6B, the two
> populations have identical module sizes, strengths and gene means, and differ only in which
> genes belong to which module. Each gives a GMP-Cor of 43.5 and 44.7, and their 50:50 mixture
> gives 23.7, a reduction of 46% relative to their mean. The mixture remains well above an
> uncoordinated population simulated with the same parameters (4.0), so a two-way mixture of
> this kind does not by itself reproduce the values we measure in Dis-Arrest. We cannot exclude
> a larger reduction from more than two subpopulations or from sparser data, and the two
> populations overlap in the UMAP embedding, so a mixture of this kind would be difficult to
> identify in our data. We therefore state this as a limitation and we have removed the
> sentence "A reduced correlation signal therefore cannot be produced by subpopulation
> structure" from the Results (lines 257–259).

**Note:** do not quote the pilot sweep over several wirings and sparsity levels. Its own
summary marks it as unfinished and says not to use it in the letter.

---

## 6. Two arguments the letter leaves out

### a. Why keep the names (add to the answer to comment 1 or 2)

The current reason, that the terms connect to your earlier papers, is weak. This one is not:

> Naming the conditions by the way growth was arrested, as the reviewer suggests, would group
> states that behave differently and separate states that behave the same. A single stress
> gives both: VapC induction gives a GMP-Cor of 27.8 at 2 h and 4.7 at 24 h, with increasing
> SDS sensitivity over the same period. SHX gives a disrupted arrest in the relaxed-stringent
> strain and a regulated arrest in a wild-type background, and gradual addition of the same
> dose to the same strain gives a regulated arrest. The names refer to the state of the
> arrested cell, which is what we measure, and not to the agent that produced it.

**Check before use:** the wild-type and gradual-SHX statements rest on lag-time data from
Ref. 1, not on measurements in this study, and your own comment on the draft asks whether the
wild-type data exist. Confirm what Fig. S16 actually shows, and attribute both to Ref. 1 in
the sentence. The 4.4 answer already concedes that neither has scRNA-seq, so the two answers
must not read as though GMP-Cor had been measured for them.

### b. The prediction that was tested (add to the answer to comment 3, or to 4.3)

This is your strongest evidence that GMP-Cor is not circular, and the letter never uses it:

> We would add that the metric has been used predictively once. The low GMP-Cor at 24 h of
> VapC induction led us to expect the other properties of the disrupted state in those cells,
> and we then measured increased sensitivity to 1% SDS and a cell size about twice that of the
> Reg-Arrest control (Fig. 5H, Extended Data Fig. S13A). GMP-Cor was measured first and the
> physiological properties afterwards, in a condition that had not previously been classified.

### c. Comment 4.3, generality (add to the existing answer)

> The VapC time course bears on this directly. Both time points inhibit translation through the
> same mechanism, yet GMP-Cor is high at 2 h and low at 24 h. Interference with translation is
> therefore not sufficient on its own to lower GMP-Cor. We cannot exclude that prolonged
> inhibition of translation is what produces the loss in both of our disrupted conditions, and
> we now state this as an open question rather than treating the two conditions as independent
> evidence of generality.

---

## 7. Quote the revised text

Reviewer 3 asked for a substantial rewrite and will look for it. Statements of the form "we
have carefully revised the manuscript" give nothing to check. For each of the four places where
the letter claims a revision, paste the new sentences:

- the definition of Dis-Arrest in the Introduction (lines 33–38);
- the description of the SHX condition in the Results (lines 124–131);
- the limitations paragraph in the Discussion;
- the revised abstract sentences.

Format to use, which also fixes the stray line-number placeholders:

> **Introduction, lines 33–38, now reads:** "..."
