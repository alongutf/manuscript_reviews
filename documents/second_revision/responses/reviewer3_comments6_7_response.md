# Reviewer #3, comments 6, 7 and 8: response draft (round 2)

Draft of 2026-12-16. Built from `documents/second_revision/reviewer_letters/Revision2_letter.docx` and the suggestions in
`documents/second_revision/responses/rebuttal2_response_suggestions.md` (§3.6, §3.7, §3.8). Comments 7 and 8 overlap and are
answered together. Every number has a source listed at the
end. Items in **[square brackets]** are placeholders or decisions for the authors. Read the "Notes for
the authors" section before sending.

---

## Comment 6: sparsity, the distribution of detection across cells, and rare subpopulations

> *[Paste comment 6 verbatim from the letter. In short: a mean of 50–200 detected genes per cell
> against a 2,000-gene panel means 90–97.5% of gene–cell entries are zero. The mean says little about
> how detection is distributed across cells, which matters for rare subpopulations such as persisters
> (<0.2% of cells, i.e. <2 cells per 1,000). The reviewer asks for a Discussion of the advantages and
> limitations of GMP-Cor here, and does not ask for new analysis.]*

### Response

We thank the reviewer for this comment, and we agree with both halves of it. The low number of
detected genes per cell is a real limitation. It is also the reason a transcriptome-wide statistic
such as GMP-Cor is useful for these data. We have rewritten the relevant Discussion paragraph (lines
444–447) to cover both points. We also added the per-cell distributions the reviewer asked about.

**1. Distributions of detection across cells (new Supplementary Fig. SX).** We now show, for every
dataset, the distribution across cells of the number of detected genes and of mRNA UMIs (rRNA
excluded), not only the mean. The reviewer's estimate is correct. Across our datasets 1.9–12.4% of
gene–cell entries are non-zero, so 88–98% are zero. The distributions also show what the mean hides:

- **They are right-skewed.** In every dataset the mean exceeds the median. For example, in a
  Reg-Arrest sample (13b) the mean is 59 genes per cell and the median 35. The 5th–95th percentile
  range is 6–183 genes.
- **Spread differs between experiments.** In the ProBac-seq starvation experiment (samples 13a/b,
  15a/b), 24–32% of cells have fewer than 20 detected genes. In the SHX and VapC datasets this is
  0–2%.
- **Sparsity does not set GMP-Cor.** Within one experiment, Dis-Arrest and Reg-Arrest cells can have
  nearly identical detection but very different GMP-Cor:

  | Sample | State | Median genes/cell | Cells with <20 genes | GMP-Cor |
  |---|---|---|---|---|
  | 13a | Dis-Arrest | 36 | 25% | 2.5 |
  | 13b | Reg-Arrest | 35 | 32% | 21.9 |
  | VapC overnight | Dis-Arrest | 176 | 0% | 4.7 |
  | VapC 2 h | Reg-Arrest | 92 | 0% | 27.8 |

  The VapC Dis-Arrest sample has the *highest* detection of all the Dis-Arrest samples and almost
  twice that of its Reg-Arrest counterpart, yet its GMP-Cor is about 6-fold lower. When we
  re-selected cells so that Reg-Arrest and Dis-Arrest samples had matched detection (about 62–68
  genes per cell, rRNA removed, n ≈ 900–1,000), GMP-Cor was 25.2 for Reg-Arrest and 2.7 for
  Dis-Arrest (9.3-fold). The replicates of each condition differed by at most 2.1. This agrees with
  the absence of a within-technique correlation between detection rate and GMP-Cor (Extended Data
  Fig. X).

**2. Why GMP-Cor can work with sparse data (advantage).** GMP-Cor does not depend on any single gene
being well measured in any single cell. It summarises the joint co-variation of about 2,000 genes
across about 1,000 cells, that is, about 2 × 10⁶ gene pairs. It compares this with a null that keeps
each gene's full distribution across cells, zeros included. Correlations that are too weak to detect
for any one gene pair add up coherently in the leading eigenvalues. This is why a correlation
spectrum can be resolved where single-gene analyses cannot. In simulations calibrated to the sparsity
of our data (96.8% zeros against a median of 96.6% in the real datasets), the leading correlated
gene module is still recovered with 91% of its eigenvector weight in the correct genes
(Supplementary Note X).

**3. What GMP-Cor cannot do (limitation): rare subpopulations.** GMP-Cor is a population-level
statistic. An eigenvalue rises above the scrambled null only if a pattern of co-variation is shared
by enough cells. A subpopulation of the size the reviewer describes (fewer than 2 persisters per
1,000 cells) cannot produce population-level coordination. GMP-Cor will not show whether its
transcription is coordinated or not. At most, a few unusual cells give a *localised* mode, carried
by those cells alone.

We now report, for every mode above the null, the **cell participation ratio**, that is, the
effective number of cells that carry it. This separates the two cases:
- In Reg-Arrest and SHX datasets the leading mode is carried by about 340–560 cells, so it is a
  population-wide pattern.
- In the pooled ProBac-seq Dis-Arrest cells, the small residual GMP-Cor comes from a leading mode
  carried by an effective 1.3 of 852 cells. This is also why the Dis-Arrest value depends on which
  cells are drawn (0.03–12.6 over ten draws of 852 cells): a draw that includes one of these few
  cells gets a mode, and a draw that does not, does not.

GMP-Cor therefore describes the coordination of the bulk of the population. Studying coordination
inside a subpopulation at the 0.1–1% level would need many more cells or prior enrichment of that
subpopulation (for example by sorting on a reporter or on regrowth). We state this explicitly.
**[Optional, if the rare-subpopulation simulation is run: "In simulations in which a coordinated
subpopulation was planted in an uncoordinated background at the experimental n, p and sparsity,
GMP-Cor exceeded the permutation null only when that subpopulation made up at least X% of cells
(Supplementary Fig. SY)."]**

**Changes to the manuscript.**
- New Supplementary Fig. SX: per-cell distributions of detected genes and mRNA UMIs for all datasets.
  The summary statistics are also in the new dataset overview table (Supplementary Table SX,
  requested by Reviewer #5).
- Discussion, lines 444–447, replaced by:

> GMP-Cor was applied to datasets in which a cell has, on average, ∼50–200 detected genes from a
> panel of ∼2,000, so that 88–98% of gene–cell entries are zero. The number of detected genes is
> also unevenly distributed across cells (Supplementary Fig. SX). This sparsity is the setting
> GMP-Cor was designed for. It does not depend on any single gene being measured well in a single
> cell. Instead, it pools weak co-variation across millions of gene pairs and compares it with a null
> that keeps each gene's distribution, zeros included. Accordingly, GMP-Cor separated conditions with
> matched detection rates (Supplementary Fig. SX; Extended Data Fig. X). The same property sets its
> main limitation. GMP-Cor is a population-level statistic. It reports the coordination shared by a
> substantial fraction of the sampled cells, and it cannot resolve the transcriptional state of rare
> subpopulations such as persisters, which make up well under 1% of cells. A few atypical cells can
> at most produce a localised mode, which can be identified by the number of cells that carry it
> (cell participation ratio). Measuring coordination within rare subpopulations will need
> substantially larger numbers of cells or prior enrichment of those cells. In the limit of very few
> detected genes per cell, the ability to detect any correlation is lost.

---

## Comments 7 and 8: zeros and dropout, differently wired subpopulations, and why single cells

> *[Paste comment 7 verbatim, together with the related paragraphs under comment 8 (the two-flock
> analogy, the 1:1 mixture, rare and slightly different subpopulations, and lines 257–259). In
> short: (a) how do the authors tell a loss of coordination from a mixture of cells running different
> regulatory programmes, in which "which genes track which" differs between groups? (b) How do they
> tell non-expression from non-detection? The reviewer asks for this to be addressed in the
> Discussion.]*
>
> *[Paste comment 8 verbatim. In short: the earlier rebuttal said bulk RNA-seq "cannot resolve a
> correlation spectrum at all", which is true only of one sample per condition; compendia of many
> bulk samples (e.g. PMID 31797920) do reveal coordinated gene sets. The authors should explain the
> sampling requirements of GMP-Cor instead. The heterogeneity response is only partly satisfactory
> (see comment 7). Lines 257–259 contradict the rebuttal to Reviewer #1. The claim that
> "single-cell GMP-Cor behaves oppositely to bulk-level measures" is not demonstrated; the reviewer
> suggests pooling existing cells into groups to test it. No wet-lab work is requested.]*

### Response

We thank the reviewer for pressing these points and for the clear chicken analogies, which we found
helpful. Comments 7 and 8 overlap: both ask how population structure and sampling affect GMP-Cor. We
therefore answer them together, in four parts:
- (a) non-expression versus non-detection (comment 7);
- (b) loss of coordination versus differently wired subpopulations, including the 1:1 mixture, rare
  and slightly different subpopulations, and lines 257–259 (comments 7 and 8);
- (c) why single cells, and the wording about bulk RNA-seq (comment 8);
- (d) the pseudobulk test of GMP-Cor (comment 8).

The reviewer is right that our earlier mixing analysis (Fig. S6A–B) changed expression *levels*
between groups and did not test groups with different *wiring*. The reviewer is also right that lines
257–259, and our earlier statement that bulk data "cannot resolve a correlation spectrum at all",
overstated our case. We have changed the text accordingly.

**(a) Non-expression versus non-detection.** In a single cell, a zero cannot be classified as
biological absence or technical dropout. Neither our method nor, to our knowledge, any other method
for data of this depth can do this, and we now say so explicitly. GMP-Cor does not need to make that
call, for three reasons:

1. **Zeros are not imputed or treated specially.** Counts are normalised per cell and z-scored per
   gene, and zeros enter the correlation matrix as observed values.
2. **The null is built from the same zeros.** The scrambled null permutes each gene's values across
   cells. It therefore keeps each gene's exact distribution, including its fraction of zeros, and
   removes only the co-variation between genes. Dropout that is random with respect to other genes
   affects the empirical spectrum and the null alike. Only co-variation that survives sampling is
   counted.
3. **Dropout attenuates correlations but cannot produce the difference between conditions.** In
   simulations with known ground truth at the experimental sparsity, going from the latent correlated
   expression to the observed sparse counts reduced GMP-Cor by 28% (45.0 → 32.6). The leading
   correlated module remained identifiable: its projection on the top modes fell only from 0.90 to
   0.87 (Supplementary Note X). Dropout therefore lowers GMP-Cor in every condition. It cannot explain
   a 6- to 9-fold difference between conditions whose detection rates are matched (comment 6, point
   1: 13a vs 13b; detection-matched re-analysis, 25.2 vs 2.7). It also cannot explain the VapC case,
   in which the Dis-Arrest sample has the higher detection.

**(b) Loss of coordination versus different regulatory programmes.** We agree that a mixture of
subpopulations with different wiring can *lower* GMP-Cor, and we now state this. Our evidence on how
far it can lower it comes from simulations and from the data.

1. **Simulation with different wiring.** In the simulation described in Supplementary Note X, we
   generated two regulated subpopulations (shared-variance fraction α = 0.8) whose gene–gene networks
   were drawn independently. The hub-and-module structure therefore differs between them: genes that
   are co-regulated in one are generally not co-regulated in the other. This is the reviewer's second
   flock. In this simulation the two subpopulations also differed in their gene means. At 50:50 and
   matched total n:

   | Population | GMP-Cor |
   |---|---|
   | Regulated subpopulation A | 19.6 |
   | Regulated subpopulation B | 16.2 |
   | **A + B, different wiring, 50:50** | **11.3** |
   | Two dysregulated subpopulations (α = 0.1), 50:50 | 4.3 |
   | Each dysregulated subpopulation alone | 0.0–0.02 |

   Mixing two differently wired, internally coordinated populations lowered GMP-Cor by about a third
   relative to the pure populations, as the reviewer predicted. The mixture still stayed about 2.7
   times above an equivalent mixture of uncoordinated cells. **[After the rewired-mixture sweep
   (Notes, item 1), replace or extend this with: "Holding gene means identical and varying the
   fraction of rewired genes (25–100%) and the mixing ratio (1–50%), the lowest mixture GMP-Cor was
   X, compared with Y for a dysregulated population at the same n, p and sparsity. To fall to the
   Dis-Arrest range would require Z or more distinct programmes at comparable frequencies."]**

2. **Splitting Dis-Arrest cells into their transcriptional clusters does not recover coordination.**
   If Dis-Arrest cells were a mixture of coordinated subpopulations with different wiring, the
   subpopulations should be more coordinated than the pool. We computed GMP-Cor separately for each
   Leiden cluster of Fig. 1H, at the same number of cells (750, three draws) and on the same
   1,094-gene panel:

   | Cells | GMP-Cor (mean ± SD) |
   |---|---|
   | All Reg-Arrest cells | 15.1 ± 1.4 |
   | Reg-Arrest cells in cluster 1 | 32.6 ± 3.6 |
   | Reg-Arrest cells in cluster 0 | 4.1 ± 1.4 |
   | All Dis-Arrest cells | 1.4 ± 1.4 |
   | Dis-Arrest cells in cluster 0 | 1.1 ± 1.2 |
   | Dis-Arrest cells in the SHX-enriched cluster 2 | 0.09 ± 0.09 |

   Neither Dis-Arrest cluster is more coordinated than all Dis-Arrest cells together. The SHX-enriched
   cluster, which is the most distinct Dis-Arrest group, has essentially no correlation above the
   null. Cluster 0, which contains both Reg- and Dis-Arrest cells, is the low-depth cluster (median
   27 counts per cell, against 53 in cluster 2 and 126 in cluster 1). Its low value for both states
   reflects depth, so we compare states within a cluster, not across clusters. **[Optional: depth-
   matched version: in the pooled ProBac-seq Dis-Arrest cells, splitting into the two Leiden
   clusters at matched n gave 7.3 ± 0.3 (high-depth cluster) and 3.3 ± 2.3 (low-depth). Both are
   far below the Reg-Arrest range, and the split tracks depth (AUC 0.94).]**

3. **The residual structure in Dis-Arrest is not a hidden subpopulation programme.** As noted under
   comment 6, the leading mode in pooled Dis-Arrest cells is carried by an effective 1–2 cells. A
   coordinated subpopulation of meaningful size would appear as a mode carried by many cells, as in
   Reg-Arrest (340–560 cells). We do not see such a mode.

4. **Mixing experimentally distinct populations.** Combining exponential cells with early VapC cells
   (Reg-Arrest) at 50:50, at matched n and on a shared 2,000-gene panel, gave GMP-Cor 41.2, against
   16.5 and 28.5 for the two pure populations. 55% of this mixture value disappears when each
   population is centred on its own means. This confirms that the increase comes from the difference
   between groups. These two populations differ mainly in expression level, so they illustrate the
   reviewer's first flock, not the second. We now describe them that way.

Taken together: differently wired subpopulations can reduce GMP-Cor, and we now say so. However, in
the simulation the reduction is partial. Splitting the measured Dis-Arrest populations into their
transcriptional clusters does not reveal coordinated subgroups, and the residual Dis-Arrest structure
sits in single cells. We therefore conclude that the low Dis-Arrest GMP-Cor is not explained by a
mixture of a few coordinated programmes. We cannot exclude a mixture of many small, differently
wired subpopulations, each too small to form its own cluster or mode. We state this as a limitation.

**(c) Why single cells, and the wording about bulk data.** We agree, and we have removed the statement
that bulk RNA-seq "cannot resolve a correlation spectrum at all". As the reviewer explains, it is true
only of a single bulk sample, or of replicates averaged before analysis. The point we should have
made is about *sampling requirements*.

- **A correlation spectrum needs many observations of one condition.** For p genes, the sample
  correlation matrix is only informative when the number of independent observations N is comparable
  to or larger than p. Otherwise the spectrum is dominated by the Marchenko–Pastur noise bulk, which
  is exactly what the scrambled null models. With p ≈ 2,000 genes, this means on the order of 10³
  observations of the *same* condition.
- **Bulk compendia measure a different quantity.** Collections such as the one the reviewer cites
  (278 profiles spanning 154 conditions, PMID 31797920) give gene–gene covariation *across
  conditions*. This shows how the regulatory network responds to changes in the environment, and it
  is a powerful approach. GMP-Cor asks a different question: how strongly genes co-vary *within one
  condition*, from cell-to-cell fluctuations under identical external conditions. The two are related
  but not equivalent.
- **Within-condition bulk replicates are too few.** A within-condition correlation spectrum from bulk
  data would need hundreds to thousands of independent cultures of the same condition. Typical
  designs have 3–10. A single scRNA-seq experiment gives about 10³ observations of one condition. In
  the reviewer's analogy, each cell is one bird measured individually, and an experiment yields a
  thousand birds rather than a few flocks.
- **What single cells do not provide.** Cells from one culture are not independent cultures. They
  share the culture's history, so GMP-Cor measures cell-to-cell coordination within a population, not
  culture-to-culture variation. We state this in the revised text.

**(d) Pseudobulk GMP-Cor.** We thank the reviewer for suggesting this test, which we carried out as
described. For each dataset we pooled the existing cells at random into groups of m = 1, 2, 5, 10
and 20 cells and summed their counts, giving N = n/m pseudo-samples. We then computed GMP-Cor on the
pseudo-samples (20 draws per m). Because pooling reduces the number of observations from about
1,000 to about 50, we accounted for this in two ways:
- We kept the ratio p/N fixed (p/N = 2) by using the 2N most variable genes at each m.
- We added a **single-cell control** for every pooled matrix: N randomly chosen single cells on the
  same gene panel. This separates the effect of *averaging* from the effect of *having fewer
  observations*.

Mean GMP-Cor per condition (new Supplementary Fig. SZ):

| Cells per pool (m) | Observations (N) | Reg-Arrest, pooled | Dis-Arrest, pooled | Reg-Arrest, single-cell control | Dis-Arrest, single-cell control |
|---|---|---|---|---|---|
| 1 | ~1,000 | 29.2 | 2.5 | 28.8 | 2.4 |
| 2 | ~500 | 22.3 | 3.4 | 16.6 | 10.1 |
| 5 | ~200 | 11.0 | 4.6 | 13.3 | 11.0 |
| 10 | ~100 | 5.4 | 5.5 | 8.8 | 5.3 |
| 20 | ~50 | 3.2 | 5.1 | 4.9 | 3.4 |

Three conclusions follow.

1. **Group averages lose the difference seen among individual cells.** At single-cell resolution,
   Reg-Arrest GMP-Cor is about 12 times that of Dis-Arrest. In pools of 10 or more cells the two are
   indistinguishable (5.4 vs 5.5 at m = 10; 3.2 vs 5.1 at m = 20). The leading eigenvalue relative to
   the null behaves the same way: it falls with pooling in Reg-Arrest (2.7 → 1.4) and rises slightly in
   Dis-Arrest (1.3 → 1.9).
2. **Most of this loss comes from having fewer observations, not from averaging itself.** The
   single-cell controls with the same N and p lose most of the difference as well: from about
   12-fold at N ≈ 1,000 to under 2-fold at N ≈ 100–50 (8.8 vs 5.3 and 4.9 vs 3.4), a residual gap
   that is within the spread between datasets. The
   test therefore shows that GMP-Cor needs many observations of one condition, which is the sampling
   requirement described in (c). It does *not* show that pooled data behave "oppositely" to single
   cells. We have therefore removed the statement that "single-cell GMP-Cor behaves oppositely to
   bulk-level measures", which this analysis does not support.
3. **The practical consequence for experimental design is the same.** Separating the two states
   needed several hundred observations of one condition. A single-cell experiment provides this from
   one culture. A bulk design would need a comparable number of independent cultures.

We also repeated the analysis on the full gene panel at every m (Supplementary Fig. SZ, lower
panels). There the contrast narrows from about 12-fold to about 3-fold at m = 20. In that design,
however, N falls to about 50 while p stays at about 2,000, far outside the regime in which the null
spectrum is reliable. The single-cell controls become highly variable there, so we present the
fixed-ratio design as the main result.

We note that this test pools cells from one culture. As the reviewer says, it is not equivalent to
independently grown cultures, which would add culture-to-culture variation.

**Changes to the manuscript.**
- **Lines 257–259** (subpopulation structure "cannot" reduce the signal) replaced by:

> Population heterogeneity can affect GMP-Cor in both directions. Subpopulations that differ in
> expression level add a between-group mode and increase GMP-Cor (Fig. S6A–B), whereas
> subpopulations that differ in which genes are co-regulated dilute each other's correlations and
> decrease it (Supplementary Note X). In simulations, however, such a mixture remained well above an
> uncoordinated population **[bound from the sweep]**. Moreover, GMP-Cor computed separately within
> each transcriptional cluster of the Dis-Arrest cells was not higher than in the pooled population
> (Supplementary Table SX). The low GMP-Cor of Dis-Arrest cells is therefore unlikely to reflect a
> mixture of a few internally coordinated subpopulations.

- **New Discussion paragraph** (after the sparsity paragraph under comment 6):

> Two further points are important for interpreting GMP-Cor. First, in a single cell a zero cannot be
> classified as absence of expression or as a technical dropout. GMP-Cor does not attempt this. Zeros
> enter the analysis as observed values, and the null model keeps each gene's full distribution
> across cells, zeros included, so that only gene–gene co-variation is scored. Dropout attenuates
> measured correlations in every condition (Supplementary Note X), but it cannot by itself create the
> difference between conditions with matched detection. Second, a reduced GMP-Cor means that a single
> correlation structure shared across the population is weaker. This can arise from a loss of
> coordination within cells, or from cells that each follow a coordinated but different regulatory
> programme. We tested the second possibility by simulation and by computing GMP-Cor within
> transcriptional clusters, and found that it does not account for the Dis-Arrest values. However, a
> mixture of many small, differently wired subpopulations cannot be fully excluded from
> transcriptome data alone. Distinguishing these cases directly will require approaches that follow
> the same cells over time or measure known regulatory pairs in single cells, for example multiplexed
> smFISH.

- Fig. S6 legend: state that S6A–B tests subpopulations differing in expression level. Add the
  different-wiring simulation as a new panel **[S6E]** and the per-cluster GMP-Cor as
  Supplementary Table SX (shared with the response to Reviewer #5, comment 2.3).
- **The statement that bulk RNA-seq "cannot resolve a correlation spectrum at all"**, and the claim
  that "single-cell GMP-Cor behaves oppositely to bulk-level measures", removed wherever they appear
  **[locate in the Introduction / Results §2.1 and in the cover letter]**. Replaced by:

> GMP-Cor characterises gene–gene coordination within a single condition. A correlation spectrum
> over p genes is informative only when the number of independent observations of that condition is
> comparable to or larger than p; otherwise it is indistinguishable from the random-matrix null. With
> p ≈ 2,000 genes this requires on the order of 10³ observations. Compendia of bulk transcriptomes
> across many conditions reveal coordinated gene sets through covariation *between* conditions
> \cite{Sastry2019}, which is a related but distinct quantity. Within one condition, bulk designs
> typically provide 3–10 replicate cultures, whereas a single scRNA-seq experiment provides ∼10³
> cells. Consistent with this, pooling our cells into groups of 10 or more removed the difference in
> GMP-Cor between Reg-Arrest and Dis-Arrest cells, and reducing the number of single cells to the
> same number of observations removed most of it (Supplementary Fig. SZ). Single cells from one culture are not
> independent cultures, so GMP-Cor measures cell-to-cell coordination within a population rather
> than culture-to-culture variation.

- New Supplementary Fig. SZ: pseudobulk GMP-Cor and λ₁/λ_max^scr against pool size, with the
  single-cell controls (fixed p/N design; full-panel design as additional panels). Methods: one
  paragraph describing the pooling, the fixed p/N gene selection and the controls.

---

## Notes for the authors (not for the letter)

1. **The rewired-mixture simulation the reviewer describes has not been run yet.** The existing
   simulation (`simulations/subpopulation_mixing_run.py`, 2026-07-14) uses different network seeds
   *and* different gene-mean draws (separate count seeds), at 50:50 only. It is the best evidence
   available now, and it already concedes the direction (mixture 11.3 < pure 16–20). The reviewer
   asked specifically about same expression, different wiring, plus rare (1–10%) and "slightly
   different" mixtures. Before sending, it is worth running a sweep with shared gene means (via
   `gene_mu=`), rewired fraction 0/25/50/100%, and mixing ratio 1/5/10/25/50%. That fills the
   bracketed bound and the optional rare-subpopulation sentence under comment 6. Estimated effort:
   a few hours, reusing `src/simulations.py`.
2. **Do not cite `Expira_biorep_t0A` as an example of population-wide modes.** Its top four modes are
   each carried by about one cell (memory note of 2026-12-15). The 340–560-cell figure comes from
   13b, 15b, 2b, VapC t5B and SHX 4A/6A only.
3. **The cluster values are not on the Table 1 scale.** They use n = 750 and a 1,094-gene shared
   panel (reporters, YFP and tetR removed), so they are lower than the per-sample values. Only compare
   rows within that table. Cluster 0 is a depth cluster. Reviewer #5 (comment 2.3) asks about the same
   cluster, so keep the two answers consistent.
4. **The detection-matched result (25.2 vs 2.7)** is the `equate_reg_n1000` run
   (`documents/first_revision/analyses/gmp_cor_provenance_analysis.md`). Cells there are still selected on total counts
   (rRNA included), which leaves a 1.6-fold mRNA depth gap. That is acceptable to quote, but say
   "detection-matched", not "depth-matched".
5. **Per-sample GMP-Cor values** (2.5, 21.9, 4.7, 27.8) are the published `sum_denoised_ev` in
   `results/data_metrics/data_metrics.csv`. These matrices keep tmRNA and lower-case reporter genes.
   If the reporter re-run for Reviewer #5 changes them, update this table.
6. The 13a and 15a matrices came from `equate_dims` drawing uniformly from pools of unequal size
   (see the provenance memo). That works *against* the Reg/Dis difference, so it does not weaken the
   13a vs 13b comparison, but do not describe these samples as depth-matched.

7. **The pseudobulk result does not support the old claim, and the draft says so.** The fixed-p/N
   run (`pseudobulk_gmp_cor_20261216_150151`, 20 draws per m; same settings as the earlier 4-draw
   run `_20261214_164102`, which it replaces) is the main result. Reg = 13b, 15b, 2b; Dis = 13a,
   15a, VapC overnight. The between-draw SDs stay large (single-cell controls up to 16 in 13a), so
   use SE or a CI of the mean for error bars, not SD. At m = 10 the single-cell control still shows
   Reg > Dis (8.8 vs 5.3) while the pooled arm does not (5.4 vs 5.5), so averaging contributes a
   little; hence "most of this loss" in conclusion 2. The condition means also hide dataset spread:
   at m = 10–20 pooled, Dis 13a (~11) is above Reg 13b and 2b (≤ 3), and 15b stays at 8–11. The
   full-panel run
   (`_allgenes_20261214_171444`, 20 draws) has N ≪ p at large m, which is why the draft treats it
   as secondary.
8. **The exponential sample (Expira) collapses on pooling**: 32.3 → 3.8 already at m = 2 (fixed
   p/N), and its single-cell control also drops, to 6.5. This fits its leading modes being carried
   by single cells, which pooling dilutes. It is left out of the letter. If the localised-mode caveat
   goes into the Discussion, this is supporting evidence for it.
9. Add the citation key for PMID 31797920 (Sastry et al. 2019, *Nat. Commun.*) to the bibliography;
   `\cite{Sastry2019}` is a placeholder key.

## Sources

| Number | Source |
|---|---|
| Per-cell detected genes and UMIs, medians and means | `results/per_cell_distributions/genes_per_cell_summary.csv`, `umi_per_cell_no_tmRNA_summary.csv`; violins `*_violin.svg` |
| Non-zero fraction 1.9–12.4%, cells with <20 genes, 5th–95th percentiles | Computed 2026-12-16 from `data_for_paper/*.csv` (genes with count > 0 per cell) |
| Per-sample GMP-Cor | `results/data_metrics/data_metrics.csv`, column `sum_denoised_ev` |
| Detection-matched 25.2 vs 2.7 | `documents/first_revision/analyses/gmp_cor_provenance_analysis.md`, run `reg_n1000_20260719_185739` |
| Participation ratio 1.3 of 852; draw range 0.03–12.6; 7.3 vs 3.3 by cluster | `results/dis_arrest_clusters/raw/dis_arrest_cluster_test_20260916_112903.txt` |
| Top mode carried by 340–560 cells in Reg/SHX datasets | Participation-ratio check of 2026-12-15 (project memory note); recompute with `scripts/eigenvalue_permutation_test.py` preprocessing before quoting |
| Per-cluster GMP-Cor (Fig. 1H) | `results/cluster_gmp_cor/cluster_gmp_cor_fig1h_20261213_134025.txt` |
| Different-wiring simulation | `results/simulation_results/raw/subpopulation_mixing_50_50_20260714_164733.txt`; `documents/manuscript/supplementary_note_simulation.tex` |
| Noise ladder 45.0 → 32.6; projection 0.90 → 0.87; 91% mass; 96.8% zeros | `documents/first_revision/analyses/eigenvector_block_recovery.md` |
| Pseudobulk GMP-Cor, fixed p/N (condition means, single-cell controls, λ₁ ratio) | `results/pseudobulk_gmp_cor/raw/pseudobulk_gmp_cor_20261216_150151.txt`; figure `…/figures/pseudobulk_gmp_cor_20261216_150151.svg` |
| Pseudobulk GMP-Cor, full panel (12× → 3×) | `results/pseudobulk_gmp_cor/raw/pseudobulk_gmp_cor_allgenes_20261214_171444.txt` |
| Exp + VapC-2h mixture 41.2 (16.5, 28.5), dGMP 0.55 | `results/simulation_results/raw/inverted_subpopulation_mixing_20260830_105044.txt` (experimental reference block) |
