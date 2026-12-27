# Checks for the tenth review (2026-12-26)

The review is the first of the paper as a new submission. It found no major weakness. The rules of checks 1 and 2 were written before they were run. Checks 3 to 6 were calculations or readings made while the review was being assessed, from results and scans already on disk, without rules written first; they are listed as such. All use plates already dated. The scores of Tests 1-5 in Table 2 stay as first scored.

## Rules written before the run

1. **Asteroids next to cataloged stars, strict rule (W5).** The rule tested in the eighth review left out an asteroid within 12 arcsec of a detection assigned to a star only if no free detection lay within 12 arcsec of it, so a match near a star still counted. New run: such an asteroid is left out of the score and out of the count of matches, whether or not it is matched, in the real and the broken searches. The unchanged setting must reproduce every saved peak.
   *Verdict:* if no outcome changes, the sentence in Section 2 ("Leaving such asteroids out of the score changes no outcome") stands and the appendix reports both rules. If a right date is lost or a wrong one appears, the paper says which rule does what.
2. **Star identifications that depend on the logged date (W10).** DASCH assigns detections to stars at the places the stars had on the logged date. 0.26% of the stars our plates can show move more than 1 arcsec in 10 yr. Without the date, an identification could at worst miss all of these. New run: that share of the detections assigned to stars, drawn at random on each plate (by a hash of the position on the plate), is treated as unassigned, so it joins the background in which asteroids are sought. The same with 1.04%, four times as many. Real and broken searches, everything else unchanged. Also counted: how many of the variable stars used move more than 0.1 arcsec per year.
   *Verdict:* outcomes that change are reported for both shares. If none changes at 0.26%, the paper says that the star identification has no effect at the level that the motions of the stars allow, and that the photometry has still not been rebuilt. If any changes, the paper says so and names the plates.

## Calculations and readings without rules written first

3. **Fields of the held-out plates (W11).** The fields of the 80 held-out plates are compared with those of the design samples. The accuracy of the same frozen fit is computed for the plates of Tests 2-5, whose fields took no part in the design.
4. **Cutouts of one DSS plate (W15).** The correlation of the errors of cutouts from the same plate, and the errors of the combined epochs in units of the quoted uncertainty, for all plates with two or more cutouts.
5. **Probability outside the night (W12).** The share of the probability of the whole search window that lies within 6 hr of the best time, for the 67 right dates.
6. **mf10245 in the logbook (W7); mc35264 with S Cnc kept (W18).** The exposure length of mf10245 is read from the record book. The stages of mc35264 computed before the bright-end cut existed are compared with those of Table 1.

**Outcomes (2026-12-26).** Outputs are in `pilot/results/review10/`. The unchanged setting reproduces every saved peak.

1. Strict rule: 67 right, 1 wrong, 82 inconclusive, the same plates as before. The lead changes by more than 1 on 15 plates, by at most 4.6 (mf29218), and the times of right dates by at most 5 min. The strict rule is recommended for future work.
2. At 0.26% (59 detections per plate in the median) no outcome changes; the lead changes by more than 1 on 5 plates. At 1.04% one right date, ir01636 of Test 2, becomes inconclusive (lead 7.8 to 2.8). 3 of the 1560 variable stars used move more than 0.1 arcsec per year. *Note:* the runs were stopped twice and started again, because they used too much memory; a plate finished before the memory fix gives an identical file after it.
3. **All 80 held-out plates lie in fields that had supplied design plates. The paper had called them "completely unseen"; that is corrected.** On the 120 plates of Tests 2-5, in 40 fields at least 7.6 degrees from any design field, the median error is 0.22 yr on 12 deep fine-scale plates (0.10-0.65, whole fields redrawn), 0.46 on 35 deep plates at 110-205 arcsec/mm, 0.91 on 13 shallow plates at 205 or less, and 1.05 on 59 at 205-450.
4. Correlation of the errors of cutouts from one plate: -0.02 (-0.07 to 0.03; 875 plates). The combined epochs scatter by 0.89 of the quoted error.
5. More than 95% of the probability of the whole window lies within 6 hr of the best time on 65 of 67 right dates; 85% on md11701 and 87% on ir00257.
6. The record book lists mf10245 (pages 48-49) as started 13:16, stopped 14:01, 45 min. The jacket (15 min) is wrong; DASCH and the catalog are right. mc35264 with S Cnc kept: the variables put first a night 8.9 d late (95% set 1.6 d) instead of 13 d late (4.2 d); the final night and time are the same.
