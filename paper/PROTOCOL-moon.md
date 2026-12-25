# The Moon as a tie-breaker, on 30 new plates: rules fixed before any plate was drawn (2026-12-25)

**Question.** Harvard's observers seldom exposed near a bright Moon. If every candidate date is also scored by where the Moon was, does the full method return the right night more often, on plates never used before?

## The one change: a Moon score
- `pilot/moon/moonscore.json`, fixed before this file was written. It is the log of how willing the observers were to expose at a given predicted brightening of the sky (Krisciunas & Schaefer 1991; from the Moon's phase, height and distance from the field), for a plate of the given limiting magnitude. Dark sky is 0; the floor is ln 0.01.
- Fitted to 16,847 logged exposures in 70 fields used earlier, each compared with the other nights within 14 days at the same sidereal time. The plates of the four earlier tests are left out. Any plate drawn here that was among the 16,847 is reported.
- The score is added at every allowed time and site, in the real search and in the 15 broken ones. Nothing else changes. Exposure time comes from the log and is not used.

## Sample
- As in Tests 2 and 3: 10 random positions (one per 36° of ecliptic longitude, latitude within ±20°), redrawn if within 10° of M44, within 3° of RA 0h, within 8° of any position of the four earlier tests, or with fewer than 3 eligible plates. Eligible: solved, one exposure, 450″/mm or finer, limit at least 13, 1 up to 4 asteroids expected, not in any earlier sample. Three plates per position. Seed 20270125.
- The condition on asteroids is there because ties arise mostly on such plates. The rate found is therefore **not** the rate for ordinary plates.
- No plate is replaced. A failure at any step counts as inconclusive.

## Method and answer rule
The full method with strictly blind light curves, in the order and with the code of Test 4 (`pilot/review`), scored twice in one pass: without and with the Moon score. Report the best date only if at least one asteroid matches within 12″, it leads every date more than 0.25 d away by at least 4, and it is at least as high as the best of the 15 broken searches.

## Scoring, once
- **Right:** reported, within 0.5 d of the logged mid-exposure. **Wrong:** reported, further off. **Inconclusive:** all else.
- **Headline:** right / 30 and wrong / reported with the Moon, beside the same without it, and every plate whose outcome changes.
- **Also:** how often the logged night ranks first; the change in its lead over the best rival; the broken searches that pass; the Moon score at the logged time.
- **Control:** the same with the Moon taken 5, 10, 15, 20 and 25 sidereal days later. If a moved Moon gains as many plates as the real one, the gain is not credited to the Moon.
- 30 plates cannot measure a small gain. If the Moon changes 0 or 1 plates, the test will be described as undecided about the gain, whatever the direction.

**Recorded after the draw and before any new plate was dated (2026-12-25).**
- **The old plates.** With the Moon score, the four earlier tests go from 55 right and 1 wrong to 57 right and 1 wrong (120 plates; rh09242 and rb07612 gained, none lost). The moved Moons gave 53, 52, 53, 50 and 58 right. At the logged time the Moon score is below -1 on 3 of 119 plates, against 20 to 56 for the moved Moons.
- **A weakness of the control.** 25 sidereal days is only about 2.4 days short of a full turn of the Moon around the sky, so that Moon stands near the real one. It is kept, and reported, but it is not a fair "wrong Moon". The rule above is not changed.
- **Overlap.** 10 of the 30 plates were among the 16,847 exposures of the fit. Without them the score changes by at most 0.004.
- **Prediction.** The success model of Figure 7 of the paper gives **14.8 ± 2.6 right** without the Moon score. The old plates suggest **0 to 2 more** with it. Wrong dates: zero to two.

**Outcome, scored once (2026-12-25, 08:47-08:50 PST).** Without the Moon score 12 right, 0 wrong, 18 inconclusive; with it 13, 0 and 17. One plate changed (mc28477). The moved Moons gave 12, 11, 9, 13 and 12 right. By the rule above the gain is undecided. Every plate is listed in `pilot/results/moon/score.txt`.
