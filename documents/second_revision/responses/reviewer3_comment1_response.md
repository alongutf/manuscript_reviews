# Reviewer #3, comment 1: response draft (round 2)

Draft of 2026-12-21. Sources:
- Letter: `documents/second_revision/reviewer_letters/Revision2_letter.docx`, Reviewer #3, Major Concern 1.
- Resubmitted manuscript: `documents/manuscript/manuscript_figure_legends.pdf`. Line numbers below refer to this PDF.
- Cited papers: `documents/literature/<PMID>.pdf`.

Items in **[square brackets]** need a decision from the authors.

## The comment, in short

1. Acknowledge earlier work on gradual versus abrupt change, including Refs. 1, 5 and 7, and say what is new.
2. Explain why "Reg-Arrest" and "Dis-Arrest" are needed when other terms exist, or drop them.

## What the cited references show

Refs. 1, 5 and 7 are numbered as in the resubmitted PDF.

| Ref | Paper | Relevant content |
|---|---|---|
| Ref. 1 | Kaplan et al. 2021, *Nature* 600:290 | The same stress applied abruptly or gradually gives different recovery dynamics. Defines a "regulated state" (fast recovery) and a "disrupted cellular state" (slow, heterogeneous recovery). Regrowth and persistence were measured; gene expression was not. |
| Ref. 5 | Battesti et al. 2011, *Annu Rev Microbiol* 65:189 (review) | RpoS accumulates under nutrient deprivation, stress and entry into stationary phase. Different stresses induce specific sRNAs or anti-adaptors that raise RpoS. Abstract only. |
| Ref. 7 | Hengge-Aronis 2002, *Microbiol Mol Biol Rev* 66:373 (review) | Many stresses cause "rapid and strong" σS induction. Carbon starvation, high osmolarity, acid pH and heat stabilize σS, whose half-life without stress is 1 to several min. Abstract only. |
| PMID 8675308 | Wayne & Hayes 1996, *Infect Immun* 64:2062 | *M. tuberculosis*. Abrupt transfer from aeration to anaerobiosis kills cells rapidly; this was shown in their earlier work and is restated here. Controlled, slow O2 depletion produces an ordered shift into two nonreplicating stages (NRP-1, NRP-2). Survival in NRP-2 depends on time spent in NRP-1. Drug susceptibility differs by stage. |
| PMID 26442507 | Hengge 2011, *EcoSal Plus* (review) | Entry into stationary phase is a "fine-tuned", gradual σS induction. Sudden starvation for carbon or phosphorus, and sudden osmotic or acid shifts, act through "emergency shortcuts" that stabilize σS within minutes. These shortcuts work by changing the σS:RssB ratio, not by RssB phosphorylation. |
| PMID 42387107 | Gervais et al. 2026, *Mol Syst Biol* 22:1531 | *E. coli*, carbon starvation, single-cell microfluidics with 22 promoter reporters. After an abrupt switch, growth stops within about 5 min; when glucose runs out gradually in batch culture, it stops within about 45 min. The expression program is homogeneous across cells and similar under both protocols. Almost all cells survive for more than 30 h. |

What these papers establish for the response:

- **Already known:** the rate of onset affects survival and recovery (Wayne & Hayes; Ref. 1). *E. coli* also has dedicated regulation for sudden nutrient loss (Hengge 2011; Refs. 5 and 7).
- **Abrupt onset does not equal disruption:** abrupt carbon starvation gives a coordinated, homogeneous response (Gervais et al.). Whether a stress is applied abruptly or gradually therefore does not decide whether the arrest is regulated or disrupted.
- **Not measured before:** previous work defined the two states by the protocol, by survival and regrowth, or by reporters for selected genes. None measured gene–gene coordination across the genome.

## Suggested response

> We thank the reviewer. We agree that the response of bacteria to gradual versus abrupt change has been studied for decades. We now discuss this work in the Introduction (lines [X–Y]). Abrupt anaerobiosis kills *M. tuberculosis*, whereas gradual O2 depletion allows an ordered shift into nonreplicating persistence (Wayne & Hayes, 1996). In *E. coli*, sudden starvation induces σS through dedicated post-translational shortcuts (Hengge, 2011; Refs. 5, 7). Abrupt and gradual carbon starvation produce a similar, homogeneous expression program (Gervais et al., 2026). The same stress applied abruptly or gradually gives different regrowth dynamics (Ref. 1).
>
> These studies show that abrupt onset does not by itself produce a disrupted state. We therefore no longer define the two states by the rate of stress onset. Earlier work identified them by the treatment protocol, by survival and regrowth, or by the expression of selected genes. Our contribution is a measurement of the state itself: GMP-Cor quantifies genome-wide gene–gene coordination in single cells against an analytic null. It assigns a culture to the regulated or disrupted state without reference to its treatment history.
>
> Reg-Arrest and Dis-Arrest are not new concepts. They abbreviate the regulated and disrupted states of Ref. 1, as used in Ref. 2. We now state this where the terms are introduced (lines 33–38). We have also removed "acute", "abrupt" and "uncontrolled" from their definitions. **[Keep the abbreviations, or replace them with "regulated growth arrest" and "disrupted growth arrest" throughout.]**

## Suggested manuscript change (Introduction, lines 33–38)

Current text (lines 35–38): "Reg-Arrest is a controlled entry into stationary phase … Dis-Arrest, in contrast, occurs when an acute stress overwhelms the regulatory network, resulting in reduced adaptability, and uncontrolled entry into a distinct growth-arrested state[1, 2]."

Proposed replacement:

> That bacteria respond differently to gradual and abrupt environmental change is long established [Wayne & Hayes 1996; 1]. *E. coli* also has dedicated regulation for sudden starvation [Hengge 2011; 5, 7], and abrupt carbon starvation can produce a coordinated expression program [Gervais 2026]. The rate of onset therefore does not determine the state of the arrested cell. Following Refs. [1, 2], we distinguish a regulated growth arrest (Reg-Arrest), in which the stress-response program is executed, from a disrupted growth arrest (Dis-Arrest), in which the regulatory network fails, and we define the two by the state of the cell rather than by how the stress was applied.

## Notes for the authors (not part of the letter)

- **Ref. 2 (Rotem et al. 2026, *Sci Adv*)** is titled "Differentiation between regulated and disrupted growth arrests…". Check whether it already uses the abbreviations Reg-Arrest and Dis-Arrest. If it does, say so in the response; it answers "why new names" directly.
- **Ref. 7.** The reviewer attributes "abrupt cessation of growth" to Ref. 7. The Hengge-Aronis 2002 abstract does not use this phrase, and the full text is not in `documents/literature/`. The phrase appears in our own abstract (lines 4–5, citing Ref. 1). Check whether the reviewer means Ref. 1.
- **Consistency with comment 2.** Do not call SHX treatment an "abrupt growth arrest". SHX is added abruptly, but the median time to elongation arrest is about 40 min (Fig. S14B), close to the about 45 min of Gervais's gradual condition. The definition above removes the need to call it abrupt.
- **Abstract, lines 4–5:** "a poorly adapted, abrupt cessation of growth" defines Dis-Arrest by its onset. Change it to match the new definition.
