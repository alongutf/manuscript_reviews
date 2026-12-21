# Reviewer #3, comment 4: response draft (round 2)

Draft of 2026-12-21. Sources:
- Letter: `documents/second_revision/reviewer_letters/Revision2_letter.docx`, Reviewer #3, Major Concern 4 (4.1–4.5).
- Resubmitted manuscript: `documents/manuscript/manuscript_figure_legends.pdf`. Line numbers refer to this PDF.
- Data: `microscopy/true_events.csv`, `microscopy/halt_times_all.csv`, `microscopy/all_positions_{exp,shx,vapc}.csv`.
- Cited papers: `documents/literature/<PMID>.pdf`; summaries in `documents/second_revision/references/reviewer3_pmids.md`.
- Builds on `reviewer3_comment1_response.md`, `reviewer3_comment2_response.md`, `reviewer3_comment3_response.md` and round 1 (`documents/first_revision/responses/reviewer3_response.md`, Major 3, 4, 12).

Items in **[square brackets]** need a decision from the authors.

## The comment, in short

| Part | Asks |
|---|---|
| 4.1 | Why not abrupt nutrient removal as an additional condition? Feasible in batch culture, even if not in the mother machine. Either outcome would be informative. |
| 4.2 | How abrupt is the arrest? Median 40 min (SD 66), some cells >200 min. What was the generation time? Nutrient removal arrests growth within ~5 min. Distinguish abrupt *exposure* from abrupt *arrest*. |
| 4.3 | Both Dis-Arrest inducers (SHX, VapC) interfere with tRNA function and translation. Is the loss of correlation a feature of Dis-Arrest or of prolonged translation inhibition? Can it generalize to arrest in natural environments? |
| 4.4 | Why no wild-type + SHX transcriptome? The relA1 spoT1 mutations may *contribute* even if they are not sufficient. The round-1 answer pointing to MG1655 in Fig. S16B is wrong: those data have no SHX and are lag times, not correlations. Gradual vs abrupt SHX in the same background would be the clean comparison. Acknowledge the limits of the bulk Reg-Arrest ± SHX experiment. |
| 4.5 | Option 1 (new experiments) or Option 2 (narrow the claims). The reviewer prefers Option 2. |

## What is already answered, and what is new

**Already answered; refer back, do not repeat:**
- The 40 min vs 45 min comparison with Gervais et al., and the removal of "abrupt" as a property of the arrest: comment 2.
- Dis-Arrest defined by the state of the arrested cell, not by the entry route: comment 3.
- Why the relaxed-stringent background was chosen: round 1, Major 3(b) and 12.
- Reg-Arrest + SHX reproduces Reg-Arrest lag times: round 1, Major 4(a); manuscript lines 132–136.

**New in this comment:**
1. The generation time before SHX (never reported).
2. Abrupt nutrient removal in **batch**, which the round-1 answer did not address (it answered only for the microfluidic device).
3. That the two inducers share a target, and whether the result generalizes to natural arrest.
4. That "not sufficient" is not "does not contribute", and the factual error in the round-1 answer about Fig. S16B.

## New numbers for this response

All from existing data; no new experiments. Script: `scripts/` **[add a small runner so the numbers are reproducible]**.

| Quantity | Value | Source |
|---|---|---|
| Interdivision time before SHX, mother–daughter pairs | median 50 min (n = 9 lineage pairs; range 40–80) | `true_events.csv` |
| Interdivision time before SHX, successive divisions per trench | median 35 min (n = 22) | `true_events.csv` |
| Time to elongation arrest, validated halts | median 40 min, mean 52 min, SD 34, IQR 40–60, 95th pct 133 min, max 220 min (n = 155) | `true_events.csv` |
| Time to elongation arrest, all tracks | median 40 min, mean 58 min, SD 46, 95th pct 151 min, max 270 min (n = 259) | `halt_times_all.csv` |
| Cells still elongating at 40 / 60 / 90 min | 46% / 21% / 8% | `true_events.csv` |
| Validated divisions after SHX | 3 of 62, at 30, 30 and 40 min; **none after 40 min** | `true_events.csv` |
| Cell area, exponential | 772 px, CV 0.30 (n = 233) | `all_positions_exp.csv` |
| Cell area, Reg-Arrest (CASP) | 334 px, CV 0.34 (n = 378) | `all_positions_shx.csv` |
| Cell area, Dis-Arrest (SHX 24 h) | 749 px, CV 0.38 (n = 364) | `all_positions_shx.csv` |
| Cell area, VapC control / VapC 24 h | 409 px / 737 px | `all_positions_vapc.csv` |

Detection limits to state honestly: frames are 10 min apart, so arrest faster than 10 min cannot be resolved; and the halt criterion requires the elongation rate to stay below threshold for 5 consecutive frames (Methods, lines 839–841), so a cell is scored as arrested only once it has stopped for 50 min. The measurement is therefore not comparable with the minute-scale numbers obtained in dedicated medium-switch setups.

## The abrupt/gradual theme: proposed resolution

This runs through comments 1, 2, 3 and 4. The response should settle it once, in comment 2, and refer back here. The position:

1. We accept the reviewer's distinction and the measurement. SHX produces abrupt **exposure**, not abrupt **arrest**. We no longer call the arrest abrupt anywhere.
2. The speed of arrest is not what separates the two states, and we no longer treat it as a criterion. The reviewer's own references make this case: nutrient removal stops growth within minutes (Cesar et al., 2022) or within ~5 min (Gervais et al., 2026), yet the cells run an ordered program — immediate deceleration, proteome remodelling within hours (Gervais), degradation of over a third of cellular protein to recycle resources (Manzanarez et al., 2026) — and almost all survive. Fast arrest can be fully regulated.
3. The converse also holds in our data, and this is the part we want to make explicit. SHX arrest is slower and far less uniform than nutrient removal, yet it lacks the hallmarks of an ordered shutdown. This is not evidence against dysregulation; it is what dysregulation looks like at the level of growth control.

Evidence for point 3, all from the manuscript's own data:

- **Elongation and division are decoupled.** Divisions stop immediately: 3 of 62 validated divisions occur after SHX addition, none later than 40 min. Elongation does not: 46% of cells are still elongating at 40 min, 21% at 60 min, and the last arrests at 220 min. In an ordered shutdown the two are coupled.
- **No reductive division.** Reg-Arrest cells complete the reductive divisions typical of entry into stationary phase and end 2.3× smaller than exponential cells (334 vs 772 px). SHX-arrested cells end at exponential size (749 px), as do VapC-arrested cells (737 vs 409 px for their control). The cells stop without the size adjustment that accompanies regulated arrest.
- **Arrest timing is heterogeneous.** Times to arrest span 0–220 min with an IQR of 40–60 min and 5% beyond 133 min, whereas the starvation program of Gervais et al. is homogeneous across cells.
- **The transcriptome agrees.** GO-term coherence falls over the SHX time course (Fig. 4C), the RpoS regulon is only weakly induced (Fig. S9A–B), and GMP-Cor is low (Fig. 3).

Phrasing to use, so that this reads as agreement rather than rebuttal: *the reviewer is right that time to arrest does not distinguish the two conditions; we therefore no longer use it, and we point instead to what the cell does while arresting.*

## Suggested response

### 4.1 Abrupt nutrient removal

> The reviewer is right, and our earlier answer addressed only the microfluidic device. Abrupt nutrient removal by filtration or washing is feasible in batch culture, and it is the most natural counterpart to our gradual-depletion condition.
>
> **[Option A — state as a limitation.]** We have not performed it, and we now say so where the conditions are introduced and in the Discussion: all conditions that reach Dis-Arrest in this study were produced by interfering with translation, and we do not know what abrupt nutrient removal would produce. Our framework makes a prediction that can be tested: because *E. coli* has dedicated regulation for sudden nutrient loss, which stabilizes σS within minutes (Hengge, 2011) and produces a coordinated, homogeneous program (Gervais et al., 2026; Manzanarez et al., 2026), we expect abrupt nutrient removal to give a regulated arrest with high GMP-Cor. As the reviewer notes, that result would be informative in itself: it would show that the rate of onset is not what produces dysregulation, which is the position we now take throughout.
>
> **[Option B — add the experiment.]** We performed abrupt carbon removal in batch culture by filtration into carbon-free medium and measured the phenotypes that define the two states: time to growth arrest, cell size, the lag-time distribution on regrowth, and sensitivity to SDS. [Results.] We did not perform scRNA-seq on this condition, so GMP-Cor is not available for it.

**Recommendation: Option A, with Option B as a phenotype-only addition if the timeline allows.** Option B without sequencing cannot give GMP-Cor, so it answers the question about *states* but not about *correlations*. It is listed as E1 in `rebuttal2_response_suggestions.md`, section 5.

### 4.2 How abrupt is the arrest; generation time

> We accept the distinction between abrupt exposure to stress and abrupt growth arrest, and we no longer describe the arrest as abrupt. We also report the measurements the reviewer asks for.
>
> Before SHX addition, cells in the mother machine divided every 50 min (median of mother–daughter interdivision intervals, n = 9; 35 min when successive divisions per trench are used, n = 22). After SHX addition the median time to elongation arrest is 40 min, with a mean of 52 min, an interquartile range of 40–60 min, and a maximum of 220 min (n = 155 validated halts; the same statistics over all 259 tracks are 40, 58 and 270 min). The mean and the spread are now given in the text and in the Fig. S14 legend, in place of the median alone. Two limits of the measurement are now stated: frames are 10 min apart, so arrest faster than 10 min cannot be resolved, and a cell is scored as arrested only after its elongation rate has stayed below threshold for five consecutive frames. These are conservative criteria and they are not comparable with the minute-scale measurements obtained in medium-switch experiments.
>
> The time to arrest is therefore of the order of one generation, which is slower than the arrest produced by removing a nutrient, and we agree that "abrupt" is not an accurate description. Part of the difference is expected from the perturbation itself: SHX must enter the cell and deplete charged seryl-tRNA before protein synthesis is affected, whereas removing the carbon source acts without delay. This is a property of how the stress is applied and is not informative about regulation.
>
> We would draw one further conclusion from these data, which we have added to the Results. The slowness is accompanied by a loss of coordination between the two processes that are coupled in a regulated arrest. Division stops immediately: of 62 validated divisions, three occur after SHX addition and none later than 40 min. Elongation does not: 46% of cells are still elongating at 40 min and 21% at 60 min. The cells consequently arrest at the size of exponentially growing cells (749 vs 772 px) and do not perform the reductive divisions seen in regulated entry into stationary phase, where cells end 2.3× smaller (334 px; Fig. S13A). Entry into stationary phase after nutrient depletion, by contrast, involves an ordered reallocation of resources — reductive division, and proteome remodelling with the degradation of a large fraction of cellular protein (Gervais et al., 2026; Manzanarez et al., 2026). Our cells stop growing without executing that program. We now present the arrest kinetics in this way: not as evidence that the arrest was abrupt, but as evidence that growth stopped without the ordered shutdown that accompanies regulated arrest.

### 4.3 Generality

> We agree, and we have narrowed the claim. Both conditions in which we measured GMP-Cor interfere with tRNA function and therefore with translation, and the manuscript should not have read as though Dis-Arrest had been demonstrated across unrelated stresses. We now state that the reduction of gene–gene correlation was measured for two translation-targeting perturbations, in two strains and with two different mechanisms, and that whether it extends to other routes into arrest is open. We have removed the sentences that implied generality (lines 45–46, 483–484) **[see the table below]**.
>
> Two qualifications belong with this. First, the perturbations differ in more than the target: VapC acts without an exogenous small molecule, in a wild-type background, and produces a different transcriptional response, with no induction of the RpoS regulon (Fig. S9C) and no overlap in enriched pathways beyond a core stress response (lines 472–483). Within the class of translation-targeting perturbations, the loss of correlation is not specific to one mechanism or one strain. Second, the states previously classified as disrupted on physiological grounds include stresses unrelated to translation, such as sodium azide (Ref. 1); GMP-Cor has not been measured for those, and we now say so explicitly rather than citing them as support.
>
> On generalizing to arrest in natural environments: we cannot do so from these data, and the manuscript now says this. The one condition here that resembles a natural route into arrest, gradual nutrient depletion, gives a regulated arrest with high GMP-Cor. Whether a disrupted arrest arises under conditions bacteria meet outside the laboratory is an open question, and one that GMP-Cor now makes measurable; we propose it as the next step rather than as something shown here.

### 4.4 The relaxed-stringent background and the missing wild-type + SHX transcriptome

> We accept this, including the correction. Our round-1 answer stated that the MG1655 data in Fig. S16B provide a comparison with a strain with an intact stringent response. The reviewer is right that those data do not include SHX and are lag times rather than gene–gene correlations. The statement was wrong and we have removed it.
>
> We also accept the logical point. Showing that the KLYR strain can undergo Reg-Arrest under other conditions shows that the relA1 spoT1 mutations are not sufficient to produce Dis-Arrest. It does not show that they do not contribute to the loss of correlation after SHX. They very likely do, and we now present this as part of the mechanism rather than as a confound. SHX in this background removes the regulator that would normally organize the response to amino-acid starvation, and the cell arrests without it. That is the state we set out to measure. We have rewritten lines 548–553 accordingly and we no longer claim that the genetic background is not the source of the phenotype. The condition is now named in full wherever it appears: "SHX applied to exponentially growing cells of a relaxed-stringent strain".
>
> We agree that SHX in a strain with an intact stringent response, and gradual versus abrupt SHX in the same background, would be the cleanest comparisons, and that they would have to be measured by scRNA-seq rather than by lag times to bear on GMP-Cor. **[We have not performed them / We have performed … ]** We now list them as the two experiments that would settle the contribution of the background, in the Discussion.
>
> On the bulk Reg-Arrest ± SHX experiment: we agree with both limitations. Adding SHX to cells already in stationary phase is not gradual exposure of growing cells, and the correlation between bulk expression profiles is not the gene–gene correlation that GMP-Cor measures. We have restated that result as what it is — evidence that SHX itself does not produce the phenotype in cells that are already arrested — and removed any implication that it addresses GMP-Cor.

### 4.5 Option 1 or Option 2

> We have followed Option 2. The claims are now restricted to what the data support: GMP-Cor as a measurement of transcriptome-wide coordination with an analytic null; a reduction of that coordination in two translation-targeting arrest conditions relative to exponential growth and to regulated arrest; and the association of that reduction with broad lag-time distributions and envelope sensitivity. Specifically, we have removed the definition of Dis-Arrest by the rate of onset (comment 3), the description of the SHX arrest as abrupt (comment 2), the claim of generality across unrelated stresses (4.3), and the claim that the genetic background does not contribute (4.4). The scope of each conclusion is stated where it is drawn, and the limitations are collected in the Discussion.

## Suggested manuscript changes

| Lines | Current | Proposed |
|---|---|---|
| 45–46 | "Acute stress leading to Dis-Arrest can arise from a range of conditions such as exposure to chemicals, unnatural starvation, or the immune response of the host" | "Growth arrest classified as disrupted has been reported for several stresses [refs]. Here we measure gene–gene coordination for two of them, both of which interfere with translation." |
| 124–131 | "Dis-Arrest is induced by abruptly exposing cells to serine hydroxamate … abrupt SHX exposure arrests growth without allowing proper regulation, which is what makes the arrest disruptive" | "Dis-Arrest is induced by adding serine hydroxamate (SHX) to exponentially growing cells of a strain with a relaxed stringent response (relA1 spoT1), so that growth stops without the regulatory program that normally organizes the response to amino-acid starvation." |
| 144–148 | "Because the synchrony of the arrest matters … We observed a uniform division arrest with no division events occurring more than 40 min after SHX addition." | "Time-lapse imaging in a mother machine shows that cells divide every 50 min before SHX addition and that divisions stop within 40 min of it, while elongation continues for longer and with considerable variability (median 40 min, mean 52 min, range 0–220 min, n = 155). Elongation and division therefore stop at different times, and cells arrest at the size of exponentially growing cells rather than completing the reductive divisions of regulated entry into stationary phase (Fig. S13A)." |
| 472–474, 483–484 | "fundamentally different in the way they disrupt cellular growth"; "Dis-Arrest is not a single phenotype, not even a defined 'state'" | "Both conditions interfere with tRNA function and therefore with translation, although by different mechanisms and in different strains, and they activate different pathways. Whether the reduction of coordination extends to arrest produced by other means remains to be measured." |
| 548–553 | "the genetic background is not the source of the phenotype …" | "The relaxed stringent response is part of the perturbation: SHX blocks seryl-tRNA charging in a strain that cannot mount the (p)ppGpp-mediated response to it. The same strain enters a regulated arrest when nutrients are depleted gradually, so the mutations alone do not produce the disrupted state, but we cannot separate their contribution from that of SHX without transcriptomes from a strain with an intact stringent response." |
| Fig. S14 legend | "no track showed clear growth or division after 40 min" | Report divisions and elongation separately, with mean, SD and the full range for elongation arrest (see comment 5). |
| Fig. 1A, 1D legends | "acute stress leading to Dis-Arrest"; "abrupt exposure to serine hydroxamate (SHX)" | Keep "abrupt exposure"; remove "acute stress" as a label for the state. |
| Discussion (limitations) | — | New paragraph: no abrupt nutrient removal; both GMP-Cor conditions target translation; no wild-type + SHX or gradual-SHX transcriptome; conclusions restricted to the conditions studied. |

## Notes for the authors (not part of the letter)

- **The SD the reviewer quotes does not match the data.** He writes "40 ± 66 min". The validated halts give SD 34 min (n = 155) and all tracks give SD 46 min (n = 259). Find out which set produced the 66 min in Fig. S14B before quoting any number back. If the published figure is wrong, correct it and say so.
- **Round 1 claimed the opposite.** The round-1 response described the arrest as "abrupt (median 40 min, i.e. well under one doubling time) and near-synchronous across individual cells". With the generation time now measured at 50 min, 40 min is not well under one doubling time, and the spread is not synchronous. The present response reverses this. Say so plainly in one sentence rather than letting the reviewer find it; he has already caught one inaccurate round-1 statement.
- **Strain genotype inconsistency.** The manuscript says relA1 and spoT1 mutations, a relaxed stringent response. The round-1 response said KLYR is ΔrelA ΔspoT, that is ppGpp⁰. These are different genotypes with different implications, and the reviewer is now reading the strain carefully. Settle which is correct and use it everywhere.
- **Generation time: n is small.** Nine lineage pairs. Consider reporting the batch doubling time from the OD records for the same medium and temperature (M9 + 0.1% casamino acids, 32 °C) alongside it, which is the number the reviewer probably wants. It is not in the repository.
- **The decoupling argument needs one check.** It rests on divisions ceasing by 40 min while elongation continues to 220 min. The division set is small (62 validated of 405 putative), and the validation criteria are strict, so late divisions could have been filtered out. Confirm that the filters do not preferentially reject post-drug divisions before this claim goes in the letter.
- **Comparison across studies.** Gervais et al. and Manzanarez et al. use different strains, media and carbon sources. Use them to establish that regulated arrest involves an ordered shutdown, not for a quantitative comparison with our timings.
- **[Decision] 4.1:** run the batch nutrient-removal experiment (phenotype only) or state the limitation. Recommendation: state the limitation and give the prediction; add the experiment only if it fits the timeline.
- **[Decision] 4.4:** offer wild-type + SHX scRNA-seq, or decline it under Option 2. The reviewer has asked for it twice. If declining, the Discussion must name it as the experiment that would settle the question.
- **Cross-check with comment 3.** That response removes "abrupt" from the definition of the state. This one removes it from the description of the arrest. Make sure both edits are applied once, not twice, in lines 124–131.
