# Reviewer #3, comment 5: response draft (round 2)

Draft of 2026-12-21 (revised after the Extended Data legends were added). Sources:
- Letter: `documents/second_revision/reviewer_letters/Revision2_letter.docx`, Reviewer #3, Major Concern 5.
- Resubmitted manuscript: `documents/manuscript/manuscript_figure_legends.pdf`, lines 144–148 and Methods lines 819–842.
- Fig. S14 and its legend: `documents/manuscript/extended_figures_legends.pdf`, page 14.
- Data: `microscopy/true_events.csv`, the manually validated events plotted in Fig. S14B–C.
- Figure script: `scripts/supplementary_figures/figure_s7.py` (it produces Fig. S14 in the resubmission).
- Overlaps with `reviewer3_comment4_response.md`, part 4.2, which uses the same numbers. The full statistics are given here, and 4.2 should refer to them.

Items in **[square brackets]** need a decision or a check by the authors.

## The comment, in short

Lines 147–148 say "uniform division arrest with no division events occurring more than 40 min after SHX". Fig. S14C (divisions) supports this. Fig. S14B (elongation) does not: median 40 ± 66 min, with some cells arresting after more than 200 min. The S14 legend says no track grew or divided after 40 min. The reviewer asks us to:
1. Resolve the discrepancy and separate division arrest from elongation arrest.
2. Reconsider "uniform".
3. Report the mean.
4. Report the time by which 95% of cells meet the elongation-arrest criterion, counting cells that never met it during the observation period.

## What the resubmitted S14 legend says, and what the data say

Current legend, panels B–C:
- "n = 155, median = 40 min, SD = 66 min".
- "Of all n = 234 evaluable cell tracks, 155 halted within the analysis window, 62 divisions were recorded … and 17 were ambiguous (did not divide but did not pass the criterion for elongation arrest)."
- "No track showed clear growth or division in the analysis window after t = 40 min."
- Panel A: "cells abruptly arrest growth".

Checked against `true_events.csv`:

| Legend item | Data | Comment |
|---|---|---|
| 234 evaluable tracks | 155 + 62 + 17 = 234 **events**, not tracks | The 62 divisions are events on 57 tracks, and 11 of these tracks also appear among the halted cells. Most divisions are before SHX. The cells scored for arrest after SHX are the **172** halted tracks (155 + 17). |
| 17 "ambiguous" | 17 tracks with fate = HALTED but no halt time | These cells did not grow over the window. Their integrated growth G ranged from −0.51 to 0.14 (median −0.05; 9 of 17 shrank). They failed only the halt-time criterion, which needs 5 consecutive low-rate frames and a length CV < 0.05. They are arrested cells with an unknown arrest time, not ambiguous cells. |
| SD = 66 min | SD = 34 min (n = 155) | 66 cannot be reproduced. The closest value is the SD of halt and division times pooled (64 min). **[Authors: find the source; most likely an error.]** |
| No clear growth after 40 min | All 172 cells have G < 0.17 over the window (20–170 min after SHX), i.e. less than 18% length gain. Before SHX, the same cells have a median G of 0.59. | Correct for "clear growth", but it conflicts in appearance with halt times up to 220 min. The two criteria measure different things (see below). |
| "abruptly arrest" | — | Remove, consistent with comments 2 and 4.2. |

**The two criteria.** Cell fate is scored by integrated growth over a fixed window: a cell is halted if it grew by less than 18% between 20 and 170 min. The halt time is the first frame after which the per-frame elongation rate stays below 0.03 for 5 frames. A cell that elongates slowly, or whose length is noisy, can be "halted" by fate yet get a late halt time. The late halt times belong to exactly such cells: for the 13 cells with halt times above 90 min, the median G over the window is 0.001. The tail in Fig. S14B is slow residual elongation, not continued growth.

## Numbers for the response

| Quantity | Value |
|---|---|
| Validated divisions at or after SHX addition | 5 of 62, at 0, 0, 30, 30 and 40 min; none later |
| Cells scored for arrest after SHX | 172; all classified as halted; none classified as growing |
| Elongation arrest, cells with a halt time (n = 155) | median 40 min, **mean 52 min**, SD 34 min, IQR 40–60 min, 90th percentile 90 min, **95th percentile 133 min**, max 220 min |
| Cells with no halt time (n = 17) | did not grow over the window, so arrested by 170 min at the latest; exact time unknown |
| Fraction of all 172 arrested, with the 17 placed at the earliest (t = 0) or the latest (t = 170 min) possible time | 40 min: 48–58%; 60 min: 72–81%; 90 min: 83–92%; 120 min: 85–95%; 170 min: 99% |
| **Time by which 95% of the 172 cells had arrested** | **between 130 and 170 min**, depending on when the 17 untimed cells arrested |
| Generation time before SHX (from comment 4.2) | ~50 min |

## Suggested response

> We thank the reviewer for checking these data. The sentence and the legend conflated two events, division and elongation, and "uniform" is correct only for division. We have rewritten both and corrected errors in the legend.
>
> **Division.** Of 62 validated division events, five occurred at or after SHX addition (at 0, 0, 30, 30 and 40 min) and none later (Fig. S14C).
>
> **Elongation.** 172 cells were followed after SHX addition. None continued to grow: over the window 20–170 min after SHX, every cell increased in length by less than 18%, whereas the same cells had a median integrated log-growth of 0.59 over a window of the same length before SHX. The time at which elongation stopped was more variable. For the 155 cells in which it could be determined, the median was 40 min, the mean 52 min, the SD 34 min and the 95th percentile 133 min; the latest cell arrested at 220 min. Cells with late arrest times elongated slowly before they met the criterion (median log-growth 0.001 over the window for cells arresting after 90 min). The SD of 66 min in the previous legend was incorrect **[authors to confirm]**.
>
> **The 95% time.** For the remaining 17 cells an arrest time could not be assigned because their length was too noisy to satisfy the criterion, although they did not grow over the window. Taking this into account, 95% of the 172 cells had stopped elongating between 130 and 170 min after SHX addition. The range depends on when these 17 cells arrested. No cell was still growing at the end of the window.
>
> **Changes to the manuscript.** We removed "uniform". Lines 144–148 now report division and elongation arrest separately, with the median, mean, 95% time and number of cells. The Fig. S14 legend has been corrected: the SD, the number of tracks (172 tracks after SHX and 62 division events; the earlier figure of 234 added events to tracks), the description of the 17 cells without an arrest time, and the word "abruptly". The legend now explains the difference between the fate criterion and the arrest-time criterion. Fig. S14 now also shows cumulative curves of division and elongation arrest. These data show that division stops within 40 min, whereas elongation stops over a broad range of times. We no longer use them to argue that the arrest is synchronous (see also our response to comment 4.2).

## Suggested manuscript changes

| Where | Current | Proposed |
|---|---|---|
| Lines 144–148 | "Because the synchrony of the arrest matters for interpreting the population as a single state, we measured it directly … We observed a uniform division arrest with no division events occurring more than 40 min after SHX addition." | "We measured the timing of growth arrest by time-lapse imaging in a mother machine (Extended Data Fig. S14, Methods). Division stopped rapidly: no validated division occurred more than 40 min after SHX addition. Elongation stopped later and over a broader range of times: the median time to arrest was 40 min (mean 52 min, n = 155), and 95% of cells had stopped elongating by 130–170 min. No cell continued to grow." |
| S14 legend (A) | "cells abruptly arrest growth" | "cells stop growing" |
| S14 legend (B) | "(n = 155, median=40min, SD=66min)" | "(B) Time from SHX addition to elongation arrest (n = 155): median 40 min, mean 52 min, SD 34 min, 95th percentile 133 min, range 0–220 min." |
| S14 legend (C) and summary | "Of all n = 234 evaluable cell tracks, 155 halted …, 62 divisions were recorded …, and 17 were ambiguous … No track showed clear growth or division in the analysis window after t = 40 min." | "(C) Times of validated divisions (n = 62 events); none occurred more than 40 min after SHX addition. Of 172 cells followed after SHX addition, none grew over the window 20–170 min (length increase < 18% for every cell). An arrest time was assigned to 155 of them. The remaining 17 did not grow over the window, but their length was too noisy for an arrest time to be assigned. Late arrest times reflect slow residual elongation. (D) Cumulative fraction of cells that have stopped dividing and that have stopped elongating; the band shows the range obtained by placing the 17 unassigned cells at the start or end of the window." |
| Fig. S14 | Panels B, C: histograms | Add panel D with cumulative curves for division and elongation arrest, as described above. Edit `figure_s7.py`. |
| Methods, after line 841 | "Halt times are reported for cells classified as halted." | Add: "Cells classified as halted for which no frame satisfied the halt-time criterion (n = 17) were included in the cumulative arrest curve as interval-censored between drug addition and the end of the scoring window." Also add the counts (172 cells scored after SHX; 62 validated divisions of 405 putative). |

## Notes for the authors (not part of the letter)

- **SD 66 min.** It cannot be reproduced from `true_events.csv` (34 min) or from `halt_times_all.csv` (46 min over 259 tracks). Pooling halt and division times gives 64 min, which may be how it arose. Confirm before saying "incorrect" in the letter.
- **`main.tex` is out of date.** Its Methods (dated 3 Sep) give 841 clean tracks, 192 admitted and 649 not evaluable. The submitted PDFs (22 Sep) give none of these numbers, and the legend gives 234. My first draft used 192 and assumed 20 non-arrested cells; that was wrong. The data support 172 cells after SHX, all halted. If 192 was correct in some version of the pipeline, find out what the other 20 tracks were before the letter says "none grew".
- **9 of the 17 untimed cells shrank** (G down to −0.51, a 40% length loss). This is either segmentation error or cell shrinkage or lysis. Either way they did not grow. It is not worth raising in the letter, but check a few in the movies.
- **"No cell grew" depends on the fate threshold.** A cell gaining up to 18% over 150 min counts as not growing. That is a low rate (the pre-SHX median is 0.59, i.e. about 80% gain), but the letter should give the threshold, as drafted, rather than say "no growth" without qualification.
- **Round 1 said the opposite.** The round-1 response called the arrest "abrupt … and near-synchronous" and quoted "79% within 60 min; 94% within 120 min". Those fractions use only the 155 timed cells. Comment 4.2 already reverses "abrupt", so one sentence there is enough.
- **Consistency with comment 4.** That response uses the gap between division arrest (≤40 min) and elongation arrest (up to 220 min) as evidence for an unregulated arrest. Keep the wording here descriptive and leave the interpretation to 4.2. Update 4.2's table: "46% still elongating at 40 min" uses the 155 timed cells; over all 172 it is 42–52%.
