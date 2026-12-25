# Can the Moon break ties between dates?

Written 25 December 2026, before the Moon score was applied to any plate of the blind tests. These plates' outcomes are already known, so this is an exploration, not a blind test.

- **Score.** `fitmoon.py`: how willing Harvard's observers were to expose at a given predicted sky brightening, for a plate of a given limiting magnitude. Fitted to 16,847 logged exposures of the test fields, leaving out all 120 test plates. Its floor is ln 0.01, so moonlight alone never rules a date out completely. Fixed in `moonscore.json`.
- **Use.** The score is added to the asteroid and variable-star scores at every allowed time and site. Light curves are strictly blind. The answer rule is unchanged: lead of at least 4, at least one asteroid, peak at least that of the best of 15 broken searches (which get the same Moon score).
- **Controls.** The same with the Moon taken 5, 10, 15, 20 and 25 sidereal days later. A gain that is real must beat these.
- **Prediction.** The score holds 0.24 units of information per plate against the 4 needed, so few ties should break: 1 to 3 more right dates of 120, no new wrong one.
