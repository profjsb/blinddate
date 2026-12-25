# Checks for the fourth review: rules written before each was run (2026-12-25)

All use plates already dated or measured, so they are checks, not new blind tests. Each is reported whichever way it comes out. The scores of Tests 1-5 in Table 2 stay as first scored.

1. **The site of the 1926 run (W7, W8).** The heliocentric fit to the plates up to November 1926 (`mfsite.py`: 101 plates, 914 measurements) is repeated
   - with the bright-end saturation cut (star at most 6 mag above the local limit), on templates and measurements;
   - with exposures averaged, on templates and measurements (`r3exp.py`, unchanged);
   - with both.
   The unchanged code must first reproduce the published 101 plates, 914 measurements, +6.507 h, and 30 in ln L.
   *Uncertainty, on the version with both:* every star's template is refitted to 40 bootstrap samples of its own light curve. Then 2000 replicates draw plates and stars independently with replacement (a measurement counts as often as its plate times its star) and one refitted template per star. Reported: the spread of the best shift, and the share of replicates that prefer Arequipa (6.512 h) to Chuquicamata (6.338 h).
   *Verdict:* the sky is said to favor Arequipa only if all four versions do and so do at least 97.5% of the replicates. The words "rules out" and the figure of 30 go in either case; the robust numbers replace them. Otherwise the paper says that the logbook, not the sky, decides the site.
2. **Broken searches that keep the local background (W5).** Reflection can carry a cluster of defects away from the asteroid tracks. New control: the unmatched detections are moved as a block by a few arcminutes perpendicular to the ecliptic, where they keep their local density and gaps but no asteroid can meet its own displaced image by moving along its track. Six displacements (+5, -5, +10, -10, +15, -15 arcmin), each with five random shifts of every variable star's curve as before, on all 149 dated plates.
   Reported: how uneven the unmatched detections are (variance over mean of counts in 20 arcmin cells); peak scores of the displaced against the reflected searches; the number of broken searches of each kind that would pass the reporting rule by themselves (lead of 4, an asteroid match); and the outcomes if the 15 reflected searches were replaced by the 15 with displacements +5, -10, and +15.
   *Verdict:* if a wrong date appears, or if the displaced peaks are higher by more than 0.5 in ln L in the median plate, the paper says that the reflections understate the background and recommends the displaced searches. Otherwise it reports agreement on these plates and says that this does not cover plates with stronger structure.
3. **Asteroid detection without selection (W9).** Every asteroid the pipeline predicts at the *logged* time (corrected by +6.51 h for plates of the 1926 run) on all 149 dated plates, whatever their outcome, counted as seen if an unmatched detection lies within 12 arcsec. Site: the first of the three at which the logged time passes the night limits. Chance matches are measured by repeating the count with the six displacements of check 2 and removed. Bins of V - V_lim as before. 95% intervals resample plates.
   *Verdict:* "too cautious" stays, with the new numbers, only if the lower end of the interval for asteroids within 0.5 mag of V_lim lies above what Equation (3) expects. Otherwise the claim is withdrawn.

**Outcomes (2026-12-25).** Outputs are in `pilot/results/review4/`.

1. The published fit is reproduced (101 plates, 914 measurements, +6.507 h, 30 in ln L). The other three versions prefer Arequipa by 28, 35, and 33. With plates, stars, and templates resampled together, 94.2% of 2000 replicates prefer Arequipa, below the 97.5% set above. **The paper therefore no longer says that the sky decides the site; the logbook does.**
2. Peak scores of displaced and reflected searches agree (median difference 0.00). With 15 displaced searches in place of the reflected ones, 66 right, 1 wrong, 82 inconclusive against 67, 1, 81: rb15763 becomes inconclusive and no wrong date appears. The reflections stay.
3. Within 0.5 mag of V_lim, 67% (59-74%) of the asteroids are seen on all plates and 12% are expected, so "too cautious" stays with these numbers.
