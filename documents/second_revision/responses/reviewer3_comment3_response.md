# Reviewer #3, comment 3: response draft (round 2)

Draft of 2026-12-21. Sources:
- Letter: `documents/second_revision/reviewer_letters/Revision2_letter.docx`, Reviewer #3, Major Concern 3.
- Resubmitted manuscript: `documents/manuscript/manuscript_figure_legends.pdf`. Line numbers below refer to this PDF.
- Earlier drafts this one builds on: `reviewer3_comment1_response.md`, `reviewer3_comment2_response.md`, and the round-1 response `documents/first_revision/responses/reviewer3_response.md`.

Items in **[square brackets]** need a decision from the authors.

## The comment, in short

The Introduction, Results and Discussion define Dis-Arrest in different ways:

| Section | What the text says | What it implies |
|---|---|---|
| Introduction, lines 35–38 | "an acute stress overwhelms the regulatory network, resulting in … uncontrolled entry into a distinct growth-arrested state" | Defined by how cells enter, and by a cause (regulatory failure) |
| Results, lines 124–131 | SHX gives a regulated arrest in wild type; the relA1 spoT1 strain is needed to reach Dis-Arrest | The same stress can give either state |
| Results, lines 379–380 | VapC "initially triggers a regulated response … which later degrades into a disrupted growth arrest" | Dis-Arrest can develop after arrest |
| Discussion, lines 488–498 | Failure of the network vs an evolved mechanism for variability "remains an open question" | The cause is unknown |

The reviewer asks what defines Dis-Arrest: how cells enter arrest, the condition that develops during arrest, or both. The definition should be the same in all three sections.

## What is new here, and what is already answered

**Already answered (do not repeat in the letter; refer back):**
- Abrupt onset does not imply regulatory failure, and bacteria have fast regulation for sudden shifts. Answered in comment 1 (Hengge 2011, Gervais et al. 2026) and comment 2, paragraph 1.
- SHX arrest is not abrupt (median 40 min vs ~45 min for Gervais's gradual starvation). Answered in comment 2; "abrupt" is removed as a property of the arrest.
- The Introduction no longer defines the states by rate of onset. The replacement text for lines 33–38 is in comment 1.
- Dis-Arrest is defined by a set of physiological outcomes that occur together. Stated in comment 2, paragraph 3.

**New in this comment:**
1. A direct question: is Dis-Arrest defined by the entry route, by the condition during arrest, or by both?
2. The cause of Dis-Arrest. The Introduction asserts regulatory failure, but the Discussion says the cause is open. The comment 1 replacement text still says "in which the regulatory network fails", so it repeats the same contradiction (see Notes).
3. Time. The VapC result, and the reviewer's reading of it, show that cells can enter arrest in a coordinated state and lose coordination later.

## Answer to the question

Dis-Arrest is defined by the condition of the arrested cell, not by the entry route. The entry route, the genetic background and the time spent in arrest determine *whether* cells reach that condition, but they are not part of the definition. This is already the position at lines 39–41 ("how to distinguish between Reg-Arrest and Dis-Arrest without knowing the history of treatment") and at lines 142–144 (comparisons made "when Dis-Arrest is clearly different than Reg-Arrest by physiological measurements, namely after about 24 h"). Lines 35–38 and 129–131 contradict it and are rewritten.

The data in the manuscript support this choice:

| Observation | Where | What it shows |
|---|---|---|
| Same strain, same drug: SHX from exponential phase gives Dis-Arrest; SHX added gradually, or to cells already in stationary phase, gives Reg-Arrest | Lines 132–136, 550–553; Fig. S16A; Ref. 1 | The stressor alone does not decide the state |
| SHX in a wild-type background gives a regulated arrest | Lines 126–128; Ref. 11 | The genetic background also matters |
| Lag-time distributions widen with time under SHX | Fig. 4D; Ref. 1 | The disrupted condition develops during arrest |
| GO-term coherence in bulk RNA-seq falls over the SHX time course | Fig. 4C | Same, at the transcriptome level |
| VapC: high GMP-Cor at 2 h, low GMP-Cor with SDS sensitivity at 24 h | Fig. 5E–H | Same, measured with GMP-Cor |

## Suggested response

> We agree that the manuscript defined Dis-Arrest inconsistently. The Introduction defined it by the way cells enter arrest and by a presumed cause, failure of the regulatory network. The Results show that the same stressor gives either state depending on the genetic background and on the state of the cells when it is applied, and the Discussion leaves the cause open. We now define Dis-Arrest by the condition of the arrested cell only, and use this definition in all sections.
>
> **Definition.** Dis-Arrest is a growth-arrested state identified by properties measured after arrest: a broad and delayed lag-time distribution on regrowth that widens with time in arrest (Ref. 1), tolerance to growth-targeting antibiotics together with increased envelope permeability (Ref. 2; Fig. 5H), no reductive division (Fig. S13A), and, shown here, reduced genome-wide gene–gene correlation (low GMP-Cor). Reg-Arrest is the arrested state without these properties, as in stationary phase after gradual nutrient depletion. Neither the route into arrest nor the underlying cause is part of the definition (Introduction, lines [X–Y]).
>
> **Route of entry.** The route into arrest affects whether cells reach Dis-Arrest but does not define it. In the relA1 spoT1 strain, SHX added to exponential cells leads to Dis-Arrest, whereas SHX added gradually or to cells already in stationary phase leads to Reg-Arrest (Ref. 1; Fig. S16A). In a wild-type background SHX produces a regulated arrest. We have removed the sentence stating that abrupt exposure "is what makes the arrest disruptive" (lines 129–131).
>
> **Time in arrest.** As the reviewer notes, Dis-Arrest can develop after growth has stopped. Our data show this for both inducers: under SHX, lag-time distributions widen (Fig. 4D) and GO-term coherence falls (Fig. 4C) with time; under VapC, GMP-Cor is high at 2 h and low at 24 h, when the cells are also sensitive to SDS (Fig. 5E–H). This is why all conditions are compared after 24 h in arrest (lines 142–144). We have rephrased the VapC result (lines 379–380): cells maintain coordinated gene expression early in induction and lose it during prolonged induction. We no longer call the 2 h VapC state a regulated arrest, because these cells already have long lag times (Fig. 5I).
>
> **Cause.** Whether the loss of coordination reflects a failure of the regulatory network or an evolved mechanism that increases variability is still open, as stated in the Discussion (lines 488–498). We have removed the causal claim from the Introduction ("an acute stress overwhelms the regulatory network … uncontrolled entry"), so the two explanations are now discussed only in the Discussion, and only as hypotheses.

## Suggested manuscript changes

| Lines | Current text | Proposed text |
|---|---|---|
| Abstract 3–5 | "a disrupted growth-arrest - a poorly adapted, abrupt cessation of growth, characterized by a broad distribution of lag times upon stress removal" | "a disrupted growth-arrest, characterized by a broad distribution of lag times upon stress removal" |
| 28–29 | "Crucially, such stress response regulatory programs require adequate time to respond and high coordination." | Delete, or: "Such programs coordinate the expression of many genes." (Hengge 2011 shows σS can be induced within minutes, so "require adequate time" is contradicted by a reference we now cite.) |
| 33–38 | Current definition (see comment) | Comment 1 replacement text, with the last sentence changed as in Notes below |
| 45 | "Acute stress leading to Dis-Arrest can arise from a range of conditions …" | "Dis-Arrest has been observed under a range of conditions …" |
| 129–131 | "In this strain, abrupt SHX exposure arrests growth without allowing proper regulation, which is what makes the arrest disruptive." | "In this strain, SHX added to exponentially growing cells leads to Dis-Arrest (Fig. 1E; Ref. 1)." |
| 134–136 | "… the important variable is the physiological state the cells are in when the stress arrives, and whether they have time to adapt." | "… the state reached depends on the physiological state of the cells when the stress arrives, not on the stressor alone." |
| 142–144 | Comparison after ~24 h | Keep. Add: "Dis-Arrest develops during arrest (Fig. 4C,D; Ref. 1), so all conditions are compared after 24 h." |
| 379–380 | "VapC induction initially triggers a regulated response during the first few hours, which later degrades into a disrupted growth arrest." | "Cells maintain coordinated gene expression during the first hours of VapC induction and lose it during prolonged induction, when they reach Dis-Arrest." |
| 483–484 | "Dis-Arrest is not a single phenotype, not even a defined 'state', but rather a cellular condition that exhibits dysregulation across different treatments." | "Dis-Arrest is therefore not a single expression program: the two inducers activate different pathways, but both reduce gene–gene coordination." |
| 488–498 | Two frameworks; cause open | Keep. Remove "under acute stress" from line 489. |
| 502–503 | "tolerance and persistence can result from dysregulation under acute stress leading to Dis-Arrest" | "tolerance and persistence can accompany the dysregulation of Dis-Arrest" |
| Fig. 1A legend | "acute stress leading to Dis-Arrest" | "SHX exposure from exponential growth leading to Dis-Arrest" |

## Notes for the authors (not part of the letter)

- **Comment 1 draft needs one change.** Its proposed Introduction text ends: "a disrupted growth arrest (Dis-Arrest), in which the regulatory network fails". This is the claim comment 3 objects to. Replace with: "… a disrupted growth arrest (Dis-Arrest), identified by a broad lag-time distribution, tolerance with increased envelope permeability and, as we show here, reduced coordination of gene expression. We define the two states by these measured properties, not by how the stress was applied or by its cause."
- **Comment 2 draft: one sentence to check.** Paragraph 2 says the disrupted outcomes "share a common cause in an overwhelmed regulatory network". It is labelled as a hypothesis, which is consistent with this response. Keep the label; do not let it become a statement of fact in the manuscript.
- **"State" vs "condition".** Comment 2 calls Dis-Arrest "a state", but lines 483–484 say it is "not even a defined 'state' … but rather a cellular condition". The reviewer's question uses the second wording. The table above replaces 483–484 so the manuscript uses "state" throughout.
- **2 h VapC.** The response says the 2 h cells are not Reg-Arrest because their lag times are long. Lines 381–384 explain the long lag by toxin clearance. Both statements can stand, but confirm the authors agree to stop calling the early VapC response "regulated".
- **Fig. 4D and Ref. 1.** The "widens with time" argument relies on Fig. 4D (lag times on the same SHX culture over time). Confirm the panel shows widening and not only a shift in the mean.
- **Comment 4.4 overlap.** The reviewer also asks for WT + SHX and gradual-SHX controls for the transcriptome. This response cites those conditions only for the phenotype (lag times). Do not imply that GMP-Cor was measured for them.
- **[Decision]** Whether to list the defining properties in the Introduction (as above), or keep the Introduction short and give the full list in a Methods or Supplementary definition box.
