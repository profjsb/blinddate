# Reruns answering the first review: rules fixed before the reruns (2026-12-24)

These are checks on plates already scored, so nothing here is a new blind test. One thing is changed at a time (`pilot/review/rvcomb.py`); everything else is the frozen code, windows, plates and answer rule.

1. **Blind light curves (W10).** The frozen code left out of each star's light curve the plate itself and every other exposure within 0.5 d of the *logged* time. A blind search cannot know the second set. Rerun with only the plate itself left out, by its number. This applies to test 2 as locked (`tb`), test 3 as locked (`lt`), test 3 without eclipsing binaries (`lp`), and the full method on all three tests. **If any right, wrong or inconclusive count changes, the paper reports the blind count as the result and gives the old one beside it.**
2. **Exact nearest-detection likelihood (W1).** Replace the asteroid term with 1 − p + p exp(−d²/2σ²)(1 + 1/(2πσ²ρ)). Report changed counts, the largest change in margin, and any reported date in which two asteroids claim the same detection.
3. **Looser night comb (W2).** Sun below −6° and field above 10° in place of −12° and 20°. Report changed counts, and the share of logged DASCH exposures that each pair of limits would exclude.
4. **Both 1 and 2 together.**

All outcomes are reported, whichever way they go. The frozen settings stay the paper's settings unless a rerun shows an error in them.

# Three new tests asked for by the reviewer: rules fixed before any draw (2026-12-25)

## A. Filters away from M44 (W9)
- **Question.** How often does the filter step name the right filter in fields other than M44?
- **Labels.** The Damon cameras, whose filter is part of the plate series: `dnb`, `dsb` blue; `dny`, `dsy` yellow; `dnr`, `dsr` red. The method never sees the series.
- **Sample.** 20 plates of each color from the 30 fields of the random tests, all away from M44; at most one plate of each color per field. Eligible: solved, solution 0, a limiting magnitude in DASCH, the 2° block fully on the plate. Drawn at random with seed 20270115. None replaced.
- **Method.** `passband.py`, unchanged, on the inner 16 tiles, as for the M44 filter plates. The class is the nearest of B (438 nm), V (545 nm) and R (641 nm).
- **Failure.** Fewer than 40 usable stars, or an error above 30 nm. The dating chain would call such a plate blue. Here it counts as a failure, whatever its color.
- **Report.** The 3 × 3 table, failures by color, and right / 60 with a 95% interval, also resampled by field.

## B. Jackets of the 1926 MF plates (W8)
- **Question.** For plates whose correction rests on continuity alone, do the original jackets agree with DASCH's date and start time, read as sidereal time?
- **Sample.** From the 836 plates with evidence C and neither V, E, A, v nor e: 35 at random among mf10104–mf10992 and 5 at random among mf10993–mf11002, after the 32-day gap. Seed 20270115. A plate with no jacket photo is replaced by the next in the draw and listed.
- **Reading.** Date, exposure length and position are read from each jacket photo and saved before DASCH's values are looked at.
- **Agreement.** The jacket's night (for example "July 12-13") contains DASCH's logged start converted to Arequipa's local time after the correction, the exposure lengths are equal, and the positions agree to 2° or better.
- **Changed before the draw.** An example (mf10500, not used) showed that jackets give the date, position and exposure length but **no start time**, and no logbook page is online. The first version of these rules asked for the start time too. So the jackets can confirm the night, not the hour. The hour rests on the whole-minute sidereal starts and on the sky.
- **Added after the jackets were read.** The telescope's logbook is online after all, as scans on the Harvard Plate Stacks server. The sidereal start times of the same 35 plates, and of all ten plates of December 1926, were read from it and saved before they were compared. Agreement: within 1 minute of DASCH's start, turned back into sidereal time with Bloemfontein's longitude.
- **Report.** Agree, disagree or unreadable, with a 95% interval, and every disagreement by name.

## C. Thirty plates with no condition on asteroids (W5)
- **Question.** What does the full method do on plates that meet only the conditions of position, scale and depth?
- **Sample.** As in PROTOCOL-limit.md (10 positions, one per 36° of ecliptic longitude, latitude within ±20°, 3 plates each, seed 20270116, away from M44 and from the 30 earlier positions), **without** the condition on the expected number of asteroids. Plates used before are left out. None replaced.
- **Method.** The full method of test 3 with the strictly blind light curves: only the plate itself is left out, by its number.
- **Answer rule and scoring.** Unchanged. Scored once. Any failure at any step counts as inconclusive.
- **Expectation.** The success model fitted to the first three tests gives a number for this sample. It is written down after the draw and before any plate is dated.

**Part C, recorded after the draw and before any download or dating (2026-12-25).** 30 plates in 10 fields; 5.5% of solved plates were eligible. Ten of the 30 are expected to hold at least one asteroid within reach, so only they could have entered test 2 or 3. The success model of Figure 7 (0.417 with one asteroid seen, 0.923 with two or more, 0.816 seen per expected) gives **8.8 ± 2.1 right**. Wrong dates expected: zero to two.
