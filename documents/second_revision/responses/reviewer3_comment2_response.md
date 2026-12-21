# Reviewer #3, comment 2: response draft (round 2)

Draft of 2026-12-21. Sources:
- Letter: `documents/second_revision/reviewer_letters/Revision2_letter.docx`, Reviewer #3, Major Concern 2.
- Resubmitted manuscript: `documents/manuscript/manuscript_figure_legends.pdf`. Line numbers below refer to this PDF.
- Cited papers: `documents/literature/<PMID>.pdf`.

Terminology is answered in `reviewer3_comment1_response.md`; this response does not repeat it. Items in **[square brackets]** need a decision from the authors.

## The comment, in short

1. Abrupt entry into growth arrest does not imply regulatory failure, and adaptation can occur after growth stops.
2. SHX elongation arrest (median 40 min, Fig. S14B) is as slow as the gradual starvation of Gervais et al. (about 45 min), so calling it abrupt is not justified.
3. What distinguishes an acute stress that activates a regulated response from one that overwhelms the network?
4. Drop the Reg-/Dis-Arrest classification and frame the comparison as natural nutrient depletion versus targeted interference with protein synthesis.

## Key evidence for the response

- **Timescales.** Gervais et al. 2026 (PMID 42387107): growth stops within about 5 min after an abrupt carbon switch, and within about 45 min when glucose is exhausted gradually. Our SHX median is 40 min (Fig. S14B). The reviewer's comparison is correct.
- **Fast regulation exists for sudden stress.** Hengge 2011 (PMID 26442507): sudden starvation stabilizes σS within minutes. Nguyen et al. 2021 (PMIDs 34135315, 33338228): nutrient fluctuations on second-to-minute timescales are common and *E. coli* has a physiology adapted to them.
- **The disrupted state is defined by several independent physiological readouts**, not by the arresting agent: broad and delayed lag-time distributions (Fig. 1E), aging of the lag distribution with arrest duration (Ref. 1), increased membrane permeability and sensitivity to membrane-targeting agents (Ref. 2; Fig. 5H), cell size comparable to exponential cells rather than the reductive division of Reg-Arrest (Fig. S13A), biphasic killing and persistence (Figs. 1C, 5B), and now reduced gene-gene correlation (GMP-Cor).
- **The classification cuts across arresting mechanisms.** VapC, a single translation-inhibiting mechanism, gives high GMP-Cor at 2 h and low GMP-Cor with SDS sensitivity at 24 h (Fig. 5E–H). SHX in a wild-type background, SHX added gradually, and SHX added to stationary-phase cells all give the regulated phenotype (lines 126–136; Fig. S16). Chloramphenicol and sodium azide also produce Dis-Arrest, and azide does not target translation (Ref. 1).

## Suggested response

> We thank the reviewer. We agree that abrupt onset does not imply regulatory failure, that bacteria have dedicated regulation for sudden shifts (Hengge, 2011) and that nutrient fluctuations on short timescales are common in natural habitats (Nguyen et al., 2021a,b). We also agree with the direct comparison: the median time to elongation arrest after SHX addition (40 min, Fig. S14B) is comparable to the approximately 45 min reported by Gervais et al. (2026) for gradual entry into starvation. "Abrupt" is therefore not an accurate descriptor of the arrest, and we have removed it as a property of the arrested state from the Abstract, Introduction and Results (lines [X, Y, Z]). We retain it only where it describes the protocol of adding the stressor.
>
> On the reviewer's question of what distinguishes an acute stress that is handled from one that overwhelms the network: our framework does not answer this, and we now say so explicitly in the Discussion (lines [X–Y]). Which perturbation disrupts which strain varies widely. SHX disrupts the relA1 spoT1 strain but produces a regulated arrest in a wild-type background, and the same strain and stressor produce a regulated arrest when SHX is added gradually or to cells already in stationary phase (lines 126–136; Fig. S16). Our hypothesis is the converse: the physiological outcomes of the disrupted state occur together, and we have reason to believe they share a common cause in an overwhelmed regulatory network. The framework classifies the resulting state; it does not predict which perturbation in which background will produce it.
>
> We considered the proposed reframing but prefer to retain the classification, because the regulated/disrupted distinction is not a claim about how growth was arrested. It is a state that was defined independently of this work by a set of physiological outcomes that occur together: broad and delayed lag-time distributions, aging of the lag distribution with arrest duration (Ref. 1), antibiotic tolerance with collateral sensitivity to membrane-targeting agents (Ref. 2), and the absence of the reductive division characteristic of regulated stationary phase. The present work adds a transcriptome-wide measurement to that set and shows that it agrees with the others. A classification by arresting mechanism would separate conditions that behave identically and group conditions that do not. VapC inhibits translation by a single mechanism, yet produces high GMP-Cor at 2 h and low GMP-Cor with SDS sensitivity at 24 h (Fig. 5E–H). Chloramphenicol and sodium azide also produce the disrupted state, and azide does not interfere with protein synthesis (Ref. 1). We have, however, adopted the reviewer's suggestion for how conditions are described: each is now named by its protocol (natural nutrient depletion, SHX in a relaxed-stringent strain, VapC induction), with Reg-Arrest and Dis-Arrest used only for the state assigned from measurements.

## Notes for the authors (not part of the letter)

- **Fig. S16 and Ref. 1.** The second and third paragraphs rely on Kaplan et al. 2021 showing that gradual SHX in the KLYR strain gives a regulated arrest. Confirm that Fig. S16 shows the gradual-SHX lag-time distribution and not only SHX added to stationary-phase cells.
- **Chloramphenicol.** Gervais et al. use 16 µM chloramphenicol during starvation with almost full 1-day survival, while Ref. 1 lists chloramphenicol as a Dis-Arrest inducer. Check that the concentrations and the physiological context differ, in case the reviewer notices.
- **Discussion text.** The second paragraph commits to adding an explicit statement of scope to the Discussion. Draft it when the Discussion is revised, and keep it consistent with the answer to comment 3.
- **[Decision]** The third paragraph concedes the naming of conditions but not the framework. If the editor weighs this comment heavily, the fallback is to use protocol names in all figure labels and headings, keeping Reg-/Dis-Arrest in the text only.
