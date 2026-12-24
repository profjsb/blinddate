# Variables as a tie-breaker when asteroids are few: rules fixed before any plate was drawn (2026-12-24)

**Question.** When a plate should hold only one to four asteroids, does adding periodic variables to the asteroid score return the right night more often, without more wrong ones?

The method below was built on the 30 plates of the earlier random test (PROTOCOL-asteroids.md). Those plates do not count here.

## Sample
- **Positions:** 10 random positions, one in each 36° bin of ecliptic longitude, latitude uniform within ±20°. Redrawn if within 10° of M44, within 3° of RA 0h, within 8° of any of the 10 earlier positions, or if fewer than 3 plates are eligible. Seed 20261228.
- **Eligible plate:** solved exposure, solution 0, logged date present (for scoring only), one exposure on the plate, 450″/mm or finer, limiting magnitude m at least 13, the 2° star block fully on the plate, and an expected asteroid count from 1 up to (not including) 4. The count is Ω × n(min(m − 1.9, 15.5), β), the paper's corrected one. Ω is the area searched, at most the central 8° × 8°.
- The number of variables on a plate is **not** a condition. It is reported.
- **Draw:** 3 plates at random per position, 30 in all, none replaced. Any failure at any step counts as "no answer".

## Method, in order
1. **Filter.** Effective wavelength from the brightness order of the stars and Gaia synthetic magnitudes (`passband.py`, unchanged). If its error is above 30 nm the plate is taken as blue.
2. **Star motions.** Date and WCS fitted together (`wcsfit.py`, sha256 2543f790…). Window = date ± 3 × 1.7 × max(formal, jackknife), cut to 1880–1995.
3. **Night comb.** Sun below −12°, plate centre above 20°, at Massachusetts, Arequipa or Bloemfontein; all three are tried.
4. **Asteroids.** Score as in the earlier test, unchanged.
5. **Variables.** VSX Miras, RR Lyrae and high-amplitude δ Scuti stars, amplitude at least 0.5 mag, mean (Miras: maximum) at least 1 mag above the plate limit, the brightest 15 M, 25 RRAB, 10 RRC and 5 HADS. Each star's period, phase and light curve are fitted to its other blue DASCH plates within 2500–5000 d of the window; the test plate and anything within half a day of it are left out. On a plate with wavelength above 500 nm the swing is scaled by Gaia's amplitudes at that wavelength and Miras are dropped.
6. **Combined score** = asteroid score + variable score, on a 10-minute grid, refined to 1 minute. Star motions set the window only.
7. **Broken searches.** Detections reflected (in x, in y, in both) and every variable's score curve slid by its own random time: 5 for each reflection, 15 in all.

## Answer rule (never uses the logged date)
Report the best date only if all three hold:
- at least one asteroid matches within 12″;
- the combined score beats every date more than 0.25 d away by at least 4;
- it is at least as high as the best of the 15 broken searches.

On the 30 design plates this gave 13 right and 0 wrong, and 1.1% of broken searches passed. The asteroid-only rule of the earlier test gave 4 right and 1 wrong there.

## Scoring
- **Right:** reported, within 0.5 d of the logged mid-exposure. **Wrong:** reported, further off. **No answer:** all else.
- **Headline:** right / 30 and wrong / reported, with 95% Clopper–Pearson intervals.
- **Comparison on the same plates:** the asteroid-only score with the earlier rule (margin 5, 3 above the reflected searches, two matches); and the number of plates whose logged night ranks first with asteroids alone against both clocks (exact McNemar test).
- **Also reported:** time offsets in minutes; variables alone; results against the number of variables; how many plates had the logged date outside the window; the broken-search pass rate.
- A plate that looks right but disagrees with its log still counts as wrong. It may be discussed separately.

## Addendum (2026-12-24, after the draw, while data were downloading and before any new plate was dated)
**Second analysis, reported separately and never in the headline: long phase tracking.** Each RR Lyrae and high-amplitude δ Scuti star is followed through all its blue DASCH plates (1885–1990) with a drifting period, instead of only those near the window. A star that cannot be tracked falls back to step 5. Same score, same answer rule. On the design plates it gave 12 right, 0 wrong, against 13 and 0, so we expect it to matter only where nearby plates are few.

**Prediction for one plate, also made before any new plate was dated.** On design plate mf10584 (2 Aug 1926) the variables put the exposure 6.3–7.2 h after its logged UT. That matches 6.53 h, the difference in longitude between Bloemfontein and Arequipa, as if the plate was taken at Arequipa and its time converted for Bloemfontein. The new sample holds a plate of the same series from the month before, mf10523 (14 July 1926). If the reading is right, its clocks should also fall about 6.5 h after the logged UT. The scoring rule (0.5 d) does not change.
