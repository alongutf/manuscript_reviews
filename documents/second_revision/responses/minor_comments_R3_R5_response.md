# Suggested responses: Reviewer #3 additional concerns (a–f) and Reviewer #5 minor comments

Draft, 21 December 2026. Line numbers refer to `documents/manuscript/manuscript_figure_legends.pdf` (submitted version).
Text in [square brackets] needs the authors' input. The **Notes** under each item are for the authors and are not part of the letter.

---

## Reviewer #3, additional concerns

### a. Correlation vs. regulatory interaction

**Response.**
We agree that a loss of correlation does not by itself show which regulatory interactions are lost, and we did not validate individual interactions. We now state this limitation in the Discussion. We also outline how it could be tested:
- Computationally, by mapping correlated gene pairs onto curated networks (RegulonDB, EcoCyc) and testing whether pairs with a known regulatory link lose correlation preferentially in Dis-Arrest.
- Experimentally, by deleting hub regulators and measuring pairs of target genes by smFISH or targeted single-cell measurements.

**Suggested Discussion text.**
"GMP-Cor measures transcriptional coordination, which we use as a proxy for regulatory function; the two are not equivalent. A reduction in GMP-Cor shows that expression has become less predictable from the expression of other genes, but not which regulatory links are affected. This could be tested by mapping correlated gene pairs onto curated regulatory networks (e.g. RegulonDB, EcoCyc), asking whether pairs with known regulatory links lose correlation preferentially in Dis-Arrest, and by perturbing hub regulators and measuring their targets in single cells."

**Notes.**
- Do not cite the eigenvector supplementary note as support here. It reports that in most conditions the top-coordination genes are not enriched for any GO term.
- An optional RegulonDB analysis (TF–target and same-operon pairs vs. matched random pairs, Reg vs. Dis) would take a few days. The reviewer is "not calling for" it. Run it only if you want a positive statement. A null result would still fit the limitation paragraph above.
- This item overlaps with (d). Answer them together, or cross-reference them.

### b. Fig. 1A panel call-out order

**Response.**
We now refer to the top panel of Fig. 1A (Reg-Arrest) before the bottom panel (Dis-Arrest).

**Suggested text (line 49 area).**
"…a regulated entry into stationary phase upon gradual nutrient depletion (Fig. 1A, top). When the stress triggering Dis-Arrest is removed (Fig. 1A, bottom), …"

**Notes.**
- Fig. 1A is also cited at line 528 without a panel label. Check that it still fits.

### c. Figs. 1B and 1C: published data; Reg-Arrest killing; "recovery phase"; Fig. 5B vs. Methods

**Response.**
- We moved Figs. 1B and 1C to Extended Data Fig. SX and describe these earlier results in the text with references [1, 2].
- The "recovery phase" in the legend refers to regrowth after the arrest-inducing condition is removed, not to the period after antibiotic removal. We now say so explicitly.
- In this assay, ampicillin is applied when the cells are diluted into fresh medium. Reg-Arrest cells resume growth almost immediately (Fig. 1E: mean lag 1 ± 13 min) and are therefore killed. Their surviving fraction falls below the detection limit (10⁻⁵) without a detectable second phase. Dis-Arrest cells have long and broadly distributed lag times, so a fraction is still non-growing when ampicillin is present, which gives biphasic killing.
- This is consistent with Rotem et al. [2]: both states are tolerant while arrested, but only Dis-Arrest cells remain tolerant after the stress is removed. We now state this in the legend and the text.
- We corrected the inconsistency between the Fig. 5B legend and the Methods. [Ampicillin was added at dilution / 2 h after dilution]. Both now give the same protocol. The Methods also give the dilution factor, the medium, the time between dilution and ampicillin addition, and the sampling times.

**Suggested legend (Extended Data Fig. SX, formerly Fig. 1C).**
"Survival under ampicillin (100 µg/ml) of Reg-Arrest and Dis-Arrest cultures after dilution into fresh medium, i.e. during regrowth from growth arrest (reproduced from Rotem et al. [2]). Reg-Arrest cells resume growth rapidly and are killed below the detection limit (10⁻⁵). Dis-Arrest cells show biphasic killing because a fraction of cells remains non-growing for long times after the stress is removed. Both states are tolerant while arrested [2]."

**Notes.**
- **Check the protocol before answering.** The Fig. 5B legend says the cells were diluted into medium containing ampicillin. Methods lines 781–785 say they were incubated for 2 h before ampicillin was added.
  - The workbook behind Fig. 5B (`kill curves/20260719_VIGA24h_TolwoATC_Prep.xlsx`, "Prep" sheet) lists, in order: wash, 1:50 dilution into fresh M9, T0 sample, add ampicillin.
  - The Reg-Arrest series in it is called "CASP dilAMP".
  - Both suggest ampicillin was added at dilution, which supports the legend and contradicts the Methods. Confirm with the person who ran the experiment.
- Confirm against Rotem et al. that its Fig. 1C protocol (ampicillin at dilution) matches the wording above. I did not re-read that paper.
- Moving 1B/1C changes the panel letters in Fig. 1. Update every call-out ("Fig. 1B,C" at line 51, "Fig. 1D–H" downstream) and the Reviewer 5 abbreviation item below.

### d. Lines 68–74 in plain language; correlation as a proxy

**Response.**
We rewrote this passage along the lines the reviewer suggested and added the limitation.

**Suggested text (replaces lines 68–74).**
"Gene–gene correlations can serve as a measurable proxy for regulatory interactions. If gene A activates gene B, the expression of B is expected to rise with the expression of A (positive correlation); if A represses B, the expression of B is expected to fall as A rises (negative correlation). If the regulation of B by A is disrupted, the expression of B can no longer be predicted from that of A, and the correlation is reduced or lost [35]. Transcriptional coordination is therefore a proxy for regulatory function, not equivalent to it (see Discussion). If Dis-Arrest originates from a loss of gene regulation rather than from the activation of specific pathways, it should appear as a loss of correlations between genes of the affected pathways."

### e. Fig. 1F: fixation

**Response.**
We added to the Fig. 1F legend that cells were fixed in formaldehyde at the time of sampling, before probe hybridization and droplet encapsulation (Methods).

**Suggested legend addition.**
"Cells were fixed with 1% formaldehyde immediately upon sampling and then permeabilized in methanol–acetic acid, so the transcript counts reflect the state of the culture at the time of sampling (Methods)."

**Notes.**
- Methods lines 603–609 say formaldehyde (1%, 30 min, room temperature), then 0.02× SSC, then MAAM at −20 °C. Check that "immediately upon sampling" is accurate: the text says "collected 1 ml from each culture following fixation".

### f. Triggered persistence

**Response.**
We agree. All arrested conditions studied here (nutrient starvation, SHX and VapC induction) are triggered by an external signal or treatment. Exponentially growing cells are used only as a reference for high GMP-Cor and were not challenged with antibiotic. We now state in the Introduction and the Discussion that our conclusions concern triggered persistence, and we make no claims about spontaneous persisters in growing cultures.

**Suggested text (end of Introduction).**
"All arrested states examined here are induced by an external trigger (nutrient depletion, SHX or toxin induction); our conclusions therefore concern triggered persistence [ref]. Exponentially growing cells serve only as a reference for highly coordinated expression."

**Notes.**
- Calling natural starvation "triggered" follows the reviewer's own wording and the usual classification (Balaban et al. 2019 consensus, *Nat. Rev. Microbiol.*). If you cite it, check that it is already in the reference list.

---

## Reviewer #5, minor comments

### 1. Fig. 1: abbreviations in the legend

**Response.**
All abbreviations in Fig. 1 are now defined in the legend: Reg-Arrest (regulated growth arrest), Dis-Arrest (disrupted growth arrest), SHX (serine hydroxamate), AMP (ampicillin), UMI (unique molecular identifier) and UMAP (uniform manifold approximation and projection).

**Notes.**
- Go through the panel artwork, not only the legend. "AMP tolerance", "AMP sensitivity" and "AMP persistence" appear in Fig. 1A. Check for other labels as well, e.g. OD, CFU, Exp.
- Apply the same check to Figs. 2–5 while you are at it.

### 2. Reg-Arrest growth conditions (lines 558–560)

**Response.**
We clarified the protocol. [Choose one, after checking the lab record:]
- *Option A:* "Cultures reached stationary phase (OD600 ≈ 0.65) about 24 h after inoculation and were held in stationary phase for a further 24 h before sampling (≈48 h after inoculation)."
- *Option B:* "Cultures reached stationary phase within 24 h of inoculation and were sampled 24 h after inoculation."

**Notes.**
- The current sentence allows both readings: "collected 24 h after entry into stationary phase, defined at OD600 ≈ 0.65, ∼24 h after inoculation".
- The Fig. 1D legend says "Arrested samples are collected after 24 hours in growth-arrest", which supports Option A. Make the Methods, the Fig. 1D legend and the Fig. 5B control all state the same protocol.
- The culture volume and vessel are already in the Methods (60 ml in a 250 ml flask for RNA-seq, lines 583–584). Make sure the Reg-Arrest sentence points to them.

### 3. Plasmid-derived probes

**Response.**
"In the VapC single-cell experiment, the strain carries a plasmid with an IPTG-inducible GFP reporter (S*GFP; Methods). Probes against the plasmid genes (*gfp*, *lacI*, *ampR*) were included [to confirm the presence of the plasmid and the induction of the reporter in each cell]. Expression of these genes depends on plasmid copy number and on the inducer, not on chromosomal regulation, so they were removed before the correlation analysis. While checking this, we found that they had not been removed from one dataset, the exponential sample of this experiment. We removed them and recomputed its GMP-Cor: 24.8 ± 1.9 (previously 32.7; Figs. 2E and 5G). The value remains far above that of the VapC 24 h sample (4.7), and the conclusions are unchanged. The Methods now give the rationale and list the removed genes."

**Notes.**
- **Scope (confirmed by the authors, 2026-12-21).** Only `Expira_biorep_t0A` is affected; there, *ampr*, *laci* and *gfp* should have been removed.
  - The published drop list matches names exactly. These three columns are lower case in this matrix, so they were kept.
  - The reporter columns that remain in the other matrices are correct as they are.
- **Size of the effect.** In the published panel (994 cells × 1,997 genes), *laci* is 38% of all counts, *ampr* 6% and *gfp* 1%.
- **Recompute.** Source: `scripts/expira_reporter_drop.py` → `results/expira_gene_filter/raw/expira_reporter_drop_20261221_200748.txt`. Same normalization as the published values; 10 scramble seeds; rest of the panel unchanged.

  | | Genes | Median UMIs/cell | GMP-Cor (median; mean ± SD; range) | Modes above edge | λmax / λscr |
  |---|---|---|---|---|---|
  | Published panel | 1,997 | 113 | 31.7; 31.5 ± 1.4; 29.7–33.8 | 9 | 17.16 / 6.94 |
  | Without ampr, laci, gfp | 1,994 | 62 | 24.8; 24.6 ± 1.9; 20.8–27.5 | 8 | 17.15 / 6.90 |

  - `data_metrics.csv` gives 32.7 for the published panel. My 31.7 is the same within scramble variation.
  - Removing the three genes nearly halves the counts per cell. The leading eigenvalue does not change.
- **Fig. 5G ordering changes.** Published values: Exp 32.7, VapC 2 h 27.8, 5 h 13.1 and 30.0, 24 h 4.7.
  - With 24.8, the exponential bar falls **below** the 2 h and one of the 5 h samples.
  - The main result, that 24 h is much lower than early times, holds.
  - Check the Results text for any claim that exponential cells have the highest value in this series, and that early VapC "retains" exponential-level correlations.
- **Known caveat.** The comment 6/7 notes found that this sample's top modes are each carried by about one cell, and that it gives about 0 under a mean-expression gene rule. Removing the reporter genes does not address that.
- **Downstream.** This sample is "Exponential 1" in Fig. 2E and the exponential reference in Fig. 5G.
  - Check every place its value is used: Fig. 2E, Fig. 5G, the pseudobulk table, and the dataset overview table for Reviewer 5 (2.3c).
  - Also check whether it went into any other comparison.
- **Wording to fix.** Methods lines 647–648 say "plasmid integrated genes"; the genes are plasmid-borne. The bracketed reason for including the probes is my inference: it is not documented in the repo.

### 4. Fig. 5C/D: UMAP axis labels

**Response.**
We added "UMAP 1" and "UMAP 2" axis labels to Figs. 5C and 5D (and to Figs. 1G and 1H).

**Notes.**
- In `scripts/figures/figure5.py`, `panel_C` and `panel_D` remove the ticks and spines and set no axis labels. Add `ax.set_xlabel('UMAP 1')` / `ax.set_ylabel('UMAP 2')`.
- Check `figure1.py` panels G/H for the same issue.

### 5. Fig. 5I: 3D lag-time plot

**Response.**
We replaced the 3D histogram with violin plots of the lag-time distribution for each condition, on a common axis, with the median and interquartile range marked.

**Notes.**
- `figure5.py` already contains a 2D violin version (`panel_I`). The figure currently calls `panel_I_3d` (line 508), so switching only needs that line changed.
- Update the legend: "(I) Lag-time distributions (violin plots; white dot, median; bar, interquartile range) of exponential (Exp), Reg-Arrest, and VapC-induced cells after short (240 min) and long (1,400 min) induction. Lag times are relative to the median lag of exponential cells."
- The violin code subtracts the median of the exponential condition (`t0`). Say so in the legend, as above, or remove the subtraction.
