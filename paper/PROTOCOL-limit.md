# The full method on 30 new plates: rules fixed before any plate was drawn (2026-12-24)

**Question.** With asteroids, pulsating stars and eclipsing binaries together, and overexposed stars left out, how often does the chain return the right night on plates never used before? On the previous 30 plates eclipsing binaries raised the count from 11 right to 15, but those plates had already been scored once.

## The one change: a brightness limit
- A variable star is used on a plate only if its typical brightness (the median of its fitted light curve) is **at most 6 mag brighter than the plate's limiting magnitude** at that spot, as given by DASCH. This holds for pulsating stars and eclipsing binaries alike.
- Points in the light curves, which come from other plates, obey the same limit.
- **Where 6 comes from.** From photometry alone, with no dating result: 546,555 blue-plate measurements of 306 eclipsing binaries. Up to 6 mag above the limit the median error is at most 0.03 mag. Beyond it a growing share of measurements is too faint: 9% are off by more than 0.5 mag at 5–6 mag, 17% at 6–6.5, 31% at 7–7.5, 59% at 8–8.5. The pattern is the same at every plate scale.
- **What it did on the 60 plates already scored.** It dropped 46 stars. Right answers stayed the same (13 and 15 of 30). Wrong answers went from 0 to 1 on the first 30 (rh09547, one matched asteroid) and stayed at 0 on the second 30. So we do not expect the limit to raise the success rate. It was not adjusted after this was seen.

Everything else is unchanged from PROTOCOL-tiebreak.md and PROTOCOL-eclipsing.md. MF plates with the known 1926 clock error are not removed from the light curves, so that the limit is the only change.

## Sample
- **Positions:** 10 random positions, one in each 36° bin of ecliptic longitude, latitude uniform within ±20°. Redrawn if within 10° of M44, within 3° of RA 0h, within 8° of any of the 20 earlier positions, or if fewer than 3 plates are eligible. Seed 20261231.
- **Eligible plate:** as before (solved, solution 0, logged date, one exposure, 450″/mm or finer, limit at least 13, star block on the plate, 1 up to 4 asteroids expected), and not used in any earlier sample of this project.
- **Draw:** 3 plates at random per position, 30 in all, none replaced. Any failure at any step counts as "no answer".

## Method and answer rule
Filter, star motions, night comb, asteroids, variables, combined score and 15 broken searches, in the order and with the code of the earlier test. Report the best date only if at least one asteroid matches within 12″, it leads every date more than 0.25 d away by at least 4, and it is at least as high as the best of the 15 broken searches.

## Scoring
- **Right:** reported, within 0.5 d of the logged mid-exposure. **Wrong:** reported, further off. **No answer:** all else.
- **Headline:** right / 30 and wrong / reported, with 95% Clopper–Pearson intervals. Scored once.
- **Planned comparisons on the same plates, same answer rule:**
  1. asteroids and pulsating stars without eclipsing binaries;
  2. the full method without the brightness limit;
  3. how often the logged night ranks first with asteroids alone and with everything (exact McNemar test).
- **Also reported:** offsets in minutes; stars dropped by the limit; what each kind of star says about the logged time; broken-search pass rate; windows that miss the logged date.
- A plate that looks right but disagrees with its log still counts as wrong. It may be discussed separately.
- **Pooling.** The 30 plates of the second test and these 30 may be added together for asteroids and pulsating stars only, the one version that both tests fixed in advance (apart from the limit).

**Expectation, stated now.** About 14 right of 30, and zero to two wrong.
