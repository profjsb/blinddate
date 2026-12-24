# Blind asteroid clock on random plates: rules fixed before any plate was drawn (2026-12-23)

**Question.** If a plate passes the paper's flow chart ("two or more asteroids expected"), how often does the full blind chain (star motions, night comb, asteroids) return the right night, and how often a wrong one?

## Sample
- **Positions:** 10 random sky positions near the ecliptic: one in each 36° bin of ecliptic longitude, latitude uniform within ±20°. Redrawn if within 10° of M44 (used to build the method) or within 3° of RA 0h (the star-motion code does not wrap), or if fewer than 3 plates there are eligible. Seed 20261225.
- **Eligible plate:** solved exposure, solution 0, logged date present (needed for scoring only), one exposure on the plate, plate scale 450″/mm or finer, limiting magnitude m at least 13, the 2° star block fully on the plate, and Ω × n(m − 0.7, β) ≥ 2. Here n is the paper's asteroid density near opposition, β the latitude of the plate centre, and Ω the area searched. The season is not used, because it would need the logged date.
- **Area searched:** the whole plate, or its central 8° × 8° if larger (download limit).
- **Draw:** 3 plates at random per position, 30 in all. No replacement: any failure at any step counts as a failure.

## Method (nothing tuned on this sample)
1. **Star motions:** `epoch_joint.py -modeC` with the tile-pooling rule, unchanged. Window = date ± 3 × 1.7 × max(formal, jackknife), cut to 1880–1995. No date means no answer.
2. **Night comb:** Sun below −12° and plate centre above 20° altitude at Massachusetts, Arequipa or Bloemfontein. All three are tried for every plate, so the site is not assumed.
3. **Asteroids:** same matching and score as for the three M44 plates (12″ tolerance, σ = 4″, same detection-probability curve). Its faint limit is Vlim = min(m − 1.9, 15.5); 1.9 is about the mean of the values used on the M44 plates (1.7, 2.0, 2.4).
4. **Controls:** the same search with detections reflected in x, in y, and in both.

## Answer rule (image only, never the logged date)
Report a date only if all three hold; otherwise the result is "no answer".
- The best score beats the best on any other date (more than 0.25 d away) by at least 5.
- It beats the best of the three controls by at least 3.
- At least two asteroids match within 12″.

On the three M44 plates the smallest values were 8.6, 6.2 and 3.

## Scoring
- **Right:** a date is reported and lies within 0.5 d of the logged mid-exposure. **Wrong:** reported, but further off. **No answer:** everything else.
- **Headline:** right / 30, and wrong / reported, each with a 95% Clopper–Pearson interval.
- **Also reported:** time offsets in minutes for right answers; how many failures had the logged date outside the star-motion window; how often a control passes the first and third tests; results against the number of asteroids expected.
- A plate that looks right but disagrees with its log still counts as wrong. It may be discussed separately.
