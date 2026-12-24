# Blind Date++

**Recover where and when an archival sky image was taken, using only what is in the image.**

Draft hunt for [SkyDex](https://skydex.org/hunts) · Josh Bloom · 23 December 2026

## The idea

Archival plates carry handwritten metadata that was later transcribed, and some of it is wrong. The sky in the image is its own record. Stars drift, asteroids move, variables pulse, and the Sun has to be down.

[Barron, Hogg, Lang & Roweis (2008), "Blind Date"](https://arxiv.org/abs/0805.0759) did the first step: dating 47 plates of M44 from stellar proper motions, with every science-quality plate good to a decade and many to months. Blind Date++ keeps that foundation and adds three things:

- **Gaia DR4** as the star catalogue
- **a day/night veto** for ground-based UVOIR images
- **asteroids and periodic variables** as fine clocks

The extension was proposed to Josh Grindlay for DASCH in October 2011: "blind" timestamping with proper motion, pulsational variables and asteroids, plus astrometry.net for position.

## What a pilot on real DASCH plates shows

| Clock | Pilot result | What it means |
|---|---|---|
| Proper motion, small area (six 20′ tiles) | 13 of 13 M44 plates (1888–1986) within 2 yr of the logged date; median error 0.8 yr | Works on nearly any deep plate |
| Proper motion, 2° × 2°, on Barron et al.'s own plates | 46 plates (1910–1975): median error 0.36 yr, against 2.6 yr in 2008. The 12 richest plates: median 0.25 yr | **About 3 months on deep plates, 4–5 months typically, 1–3 yr on poor ones** |
| Proper motion, frozen model, 50 random plates in 14 other fields | 35 dated, median error 1.2 yr. Fine-scale plates reaching magnitude 15.5: 13 of 13 dated, median 0.34 yr; a second sample gave 0.34 yr again (8 of 8), and a third, near the ecliptic, 1.5 yr (14 of 14). All 35 deep plates together: 0.46 yr. Patrol plates fail | **Holds away from M44, if the plate is fine-scale and deep** |
| Proper motion with a full WCS refit, unseen plates | Date and high-order distortion solved together. 16 of 16 deep plates at 110″/mm or finer dated, median 0.22 yr. 16 of 16 shallow plates dated, median 1.2 yr. 48 deep plates at 163–179″/mm: median 1.3 yr, 45 within 3 yr | **This is now the star-motion method. Plate scale largely sets the error** |
| Passband from star colours | 77 labelled plates: blue 424–458 nm, yellow 538–602, red 602–662 | Recovers a lost filter record |
| Day/night veto | 510 plates in a sample of about 106,000 solved, dated exposures have logged times that none of 8 Harvard-era sites could have observed | Finds bad times with no image analysis |
| Asteroids, blind | Three plates (1903, 1934, 1947), searched over 3–14 yr with no logged date: right night each time, +10 ± 6, −4 ± 16 and −5 ± 13 min from the log | **Minutes, from the image alone** |
| Asteroids, blind, 30 random plates near the ecliptic | Rules fixed first: **4 right nights, 1 wrong, 25 no answer** (13%, 95% interval 4–31%). Right times are within about 15 min | **Works only when enough asteroids are on the plate** |
| Asteroids and variables together, 30 new random plates | Rules fixed first: **11 right nights, 0 wrong, 19 no answer** (37%, 95% interval 20–56%). Ten of the 11 times are within 12 min; the other exposed a log error. Asteroids alone under the same rule would have given 6 | **Best chain so far; helps most with 10 or more variables on the plate** |
| The same 30 plates with eclipsing binaries added | An after-the-fact analysis: rules fixed before any eclipsing binary was scored, but the plates had been scored once already. **15 right, 0 wrong, 15 no answer** (50%, 95% interval 31–69%); 14 of the 15 times are within 20 min | **Promising; needs new plates to confirm** |
| The full method, 30 more random plates | Asteroids, pulsating stars, eclipsing binaries and a brightness limit, all fixed in writing first ([PROTOCOL-limit.md](paper/PROTOCOL-limit.md)): **18 right nights, 0 wrong, 12 no answer** (60%, 95% interval 41–77%). All 18 times are within 14 min of the log. Leaving out the eclipsing binaries, or the limit, changes no answer. Asteroids alone gave 12, against 4 on each earlier set, so part of the gain is luck in the plates. |
| Star motions on 3,000 random DSS-I images | Rules fixed first ([PROTOCOL-dss.md](paper/PROTOCOL-dss.md)): **every image dated, median error 0.23 yr, 97% within 1 yr**. Five of 1,279 plates were flagged as wrong by more than 1 yr, and outside records or asteroids confirm all five. One, S673, is labelled J7858 (1982) but is plate J8842 (8 Oct 1983) | **Works on survey images; finds wrong years and swapped plates** |
| DSS-I header times against asteroids | Rules fixed first ([PROTOCOL-dss-time.md](paper/PROTOCOL-dss-time.md)): the header date is one day early on 33 of 41 POSS-I plates (80%, 95% interval 65–91%). Palomar's log agrees on all 41 and gives 73% for the 588 plates sampled. The one-day error was [already known](https://github.com/nichher/poss1-plate-dates). Southern header times hold up | **A few asteroids fix the day once the date is roughly known** |
| Archive error found | 899 MF plates, 10104–11002 (Apr–Dec 1926), are logged 6.51 h too early. DASCH converted their sidereal times with Bloemfontein's longitude, but they were taken at Arequipa. 28 of 29 plates with three or more pulsating stars confirm it and one cannot tell. Eclipsing binaries, a separate set of stars, give +6.54 ± 0.03 h, and confirm it on 41 of 44 plates with none against; asteroids on another put it 6.52 h late, as predicted beforehand | **Real corrections are there to find** |
| Asteroids, using the logged date | 7 of 7 predicted asteroids found within 7″ on two plates (1903, 1934); clock offsets +10 ± 4 and −8 ± 8 min | **Minutes, not days** |
| RR Lyrae (SU Dra) | One star on one plate: 6 h uncertainty in a 15.9 h cycle | Weak alone; needs many stars |

Limits of these results:

- **Magnitude and colour terms are essential.** Without them, three early 2° test plates came out 0.5–1.3 yr early. The final model was chosen on 18 other plates, then applied to Barron et al.'s plates.
- **Shallow plates broke the older tile-by-tile fit**, which needed enough stars in every 20′ tile. Pooling tiles fixed that, and the WCS refit needs no such rule. On 16 unseen shallow plates both dated all 16, with no clear winner (median 1.2 yr for the refit, 0.8 yr for tiles; the refit had fewer big misses).
- **The 10-inch MF series is not at fault.** Its first nine deep plates looked bad, so 48 more were tested under [rules fixed first](paper/PROTOCOL-mf.md). MF does no worse than other telescopes of the same scale on the same fields. Star positions scatter by about 4.5 µm on every telescope's plates, so a coarse plate gives a coarse date.
- **Plates of the same field err together** (p = 0.001). The cause is only partly known, so averaging many plates of one field helps less than their number suggests.
- **The proper-motion fit never sees the logged date.** Shuffling the proper motions among stars destroys the signal.
- **The three M44 asteroid dates are demonstrations.** They were not picked at random. On 30 random plates the success rate was 4 in 30.
- **Most plates hold too few asteroids.** The first count (2 or more, down to 0.7 mag above the plate limit) expected 4.2 per plate; there were 1.5. Counting to 1.9 mag above the limit gives 1.5. Asking for 4 by that count passes 1.2% of solved plates near the ecliptic. On 30 new plates that count expected 1.8 and 1.4 were there, so it holds up.
- **A reported date can be wrong.** With asteroids alone, one of five was, from two chance matches. With pulsating stars none of 29 was, over 60 plates, but the true rate could still be as high as 12%.
- **Overexposed stars mislead.** The eclipsing binary S Cnc (magnitude 8) reads about 1.1 mag too faint on deep plates even outside eclipse. A star more than 6 mag brighter than the plate limit is now left out.
- **Eclipsing binaries are unproven.** They added four right answers on plates already scored without them, and none on 30 new ones.
- **Catalogue periods do not reach back a century.** By 1940 the listed phases of RR Lyrae stars are close to random. They have to be refitted to other plates of the same era.
- **Three wide-field patrol plates failed** the proper-motion fit (too few matched stars). Patrol series are a large share of DASCH.

## Head to head with Barron et al. (2008)

![Date errors for the same plates, and fitted wavelength by filter label](pilot/results/barron_and_passband.png)

**Finding the plates.** The paper lists no plate numbers, but its Figure 6 is vector graphics, so each plate's true date, estimate and error bar can be read off. The extraction reproduces the paper's own table (bias +1.68 and −5.28 yr). Of the 47 dates, 46 match MC-series plates scanned at Harvard in 2006. The last fits mc38530, which has no scan in DR7.

| Same 46 plates | Barron et al. | This work, 0.9° field like theirs | This work, 2° field |
|---|---|---|---|
| Median error, all | 2.63 yr | 0.84 yr | **0.36 yr** |
| Median error, science-quality (27) | 1.30 yr | 0.87 yr | **0.40 yr** |
| Median error, low-quality (19) | 4.28 yr | 0.80 yr | **0.32 yr** |
| Scatter (rms), science-quality | 3.27 yr | 2.05 yr | **0.99 yr** |
| Bias, science-quality | +1.68 yr | −0.15 yr | −0.17 yr |
| Within 1 yr | 12 | 28 | **39** |

On the science-quality plates, about half the gain comes from Gaia and better modelling at the same field size. The rest comes from using more of the plate.

- **Pixels only.** The fit uses raw scan positions, not DASCH's calibrated sky positions, which might carry the logged date. Using DASCH's positions gives nearly the same answer (0.40 yr).
- **Null.** Scrambling the motions among stars puts none of the 46 plates within a year.
- **Errors are underestimated.** Real scatter is 1.7 times the formal error, so the quoted errors in the results file are scaled up by 1.7. That factor was measured on these same plates.
- **Pairing.** Several plates share a plotted date, so which 2008 estimate belongs to which plate is arbitrary within those groups. One 1910 plate (mc00355) is a looser match, and mc00350 was the spare. mc35326 had been used in an earlier test.
- **Worst cases:** mc21474 (−2.7 yr, only 399 stars), mc00355 (−2.5 yr) and mc39053 (+2.0 yr, cause unknown).

## Filter from star colours

Red stars look brighter on a red plate than on a blue one. For each trial wavelength, predict every star's brightness, fit the plate's response curve, and keep the wavelength with the least scatter. Two star models were tried: Gaia's synthetic UBVRI photometry, and a plain blackbody at Gaia's temperature.

| Harvard's label | Plates | UBVRI model, median (range) | Temperature only, median (range) |
|---|---|---|---|
| Blue (no filter noted) | 55 | 438 nm (424–458) | 391 nm (369–428) |
| Yellow | 14 | 556 nm (538–602) | 552 nm (524–584) |
| Red | 8 | 626 nm (602–662) | 653 nm (601–735) |

- **Temperature alone separates the three groups with no overlap**, but reads about 45 nm too short on blue plates, probably because real stars are not blackbodies there. Use the UBVRI model for the wavelength.
- **With the UBVRI model, one yellow plate (dny00158) sits on the yellow/red boundary**, at 602 ± 20 nm.
- **It finds lost filter records.** Six MC plates have no filter in the digital class field, but DASCH's colour term and this fit both say yellow or red. Their paper jackets agree, by hand: "Iso plate, screen A" (mc00796, mc00827, mc00897), "Yellow screen" (mc05116), "Yellow" (mc07895) and "+ Red" (mc40483). I read "screen A" as a yellow filter; that is an inference.
- **Two more turned up as a blind check.** ir09561 and ir09564 have no class in the digital record. The fit gave 543 and 550 nm, and both jackets turned out to be marked L′g, the yellow class. They are not in the table above.
- **Limits.** The filter plates were picked using DASCH's colour term, so this tests agreement with the labels, not how often filters go unrecorded. That colour term carries nearly the same information (correlation −0.99); what this adds is a wavelength in nm from Gaia alone. The result is one effective wavelength, not a full response curve.

Barron et al. also guessed the band, by matching brightness order to USNO-B, and found all their plates blue. This agrees.

## Three changes to the original plan

**1. Hunt for wrong dates, not missing ones.** Of 105,987 solved exposures sampled at 16 sky positions, only 193 had no date, and all but 5 of those were on plates with another dated exposure.

**2. Score asteroids and variables together.** A main-belt asteroid moves about 25″ per hour, so a 2″ position error is about 5 minutes. Variables only give time modulo their period, and plate photometry is noisy (about 0.15 mag). But when one to four asteroids leave several dates open, the variables can pick the right one.

**3. Never trust one asteroid alone.** With the date known only to about 6 months, a single asteroid track will cross an unrelated uncatalogued speck about twice per plate crossing (estimated from the 1903 plate). It needs a second asteroid or a set of variables that agree, and the date must beat 15 broken searches of the same plate.

## Where to look first

| Target list | Size | Goal |
|---|---|---|
| A. Fails the day/night veto | 510 plates in the pilot sample | Find the correct time |
| B. Logged accuracy of 1 day | About 1% of exposures (roughly 4,000–5,000, extrapolated from two stars) | Recover the hour |
| C. Scanned but no position | About 13,000 plates (3% of 429,274) | Solve position, then date |
| D. Everything else | About 415,000 solutions | Catch wrong years and swapped plates |

**First confirmed error: MF plates 10104–11002 (4 April to 15 December 1926).** The logbooks give local sidereal time. DASCH lists these plates at Bloemfontein and converted with its longitude, but the telescope was still at Arequipa, so 899 plates (979 exposures) are logged 6.51 h too early. Every plate, with its corrected time and evidence, is in [this list](pilot/results/mf/mf1926_corrected_times.csv) and in the paper's appendix. 46 plates are confirmed on their own, including two of the last ten (10993–11002), which follow a 32-day pause. mf10848 also has the wrong date. DASCH's known-issues page does not list the error, and it has not been reported to them.

**Next lead: the FA series.** 402 of the 510 vetoed plates are FA, and 381 of those are from 1949, 1950 and 1954. That pattern suggests a batch logging error. A 12-hour (AM/PM) shift makes 92% of them observable, but a 10-hour shift does nearly as well (89%), so the cause is open. An asteroid check failed: FA plates are shallow, and only one flagged plate near the ecliptic qualified. The answer may be in the logbook photographs.

## Procedure for each plate

1. **Position.** Compare star positions with Gaia at the listed centre. If they don't match, solve blind with a local astrometry.net install. Record centre, scale, rotation and parity. *Pass: at least 30 matched stars and a match that survives a false-position control.*
2. **Filter.** Fit the effective wavelength from the brightness order of the stars, using Gaia synthetic magnitudes (`pilot/passband.py`). Compare it with the plate's class and jacket. This comes early because it sets how bright each variable should look in step 6.
3. **Epoch.** Find a rough date by matching to Gaia stars moved to trial years from 1850 to 2030. Then refit the plate's whole WCS to Gaia positions at the plate's epoch: scale, rotation and shear plus SIP distortion up to order 7, with shifts in magnitude and colour. Solve for the date in the same fit, since a refit at the wrong date absorbs star motion. Work from raw pixel positions, use a robust loss, and take errors from a jackknife over plate regions. Write the solution as a FITS TAN-SIP header (`pilot/wcsfit.py`). *Output: a date window.*
4. **Day/night veto.** Drop every time when the Sun is up or the field is down at the plausible site. For M44 from Cambridge (Sun below −12°, field above 20°) this leaves 18.5% of all hours and 278 nights a year. If the site is unknown, carry each candidate site as a separate hypothesis.
5. **Asteroids.** Propagate every asteroid brighter than the plate limit across the surviving times. Match to uncatalogued detections. *Output: a score at every time.*
6. **Periodic variables**, both pulsating stars and eclipsing binaries. For every known variable on the plate, predict its brightness at each time, in the plate's filter.
   - Mean brightness and peak-to-peak swing: from VSX and Gaia, scaled to the fitted wavelength
   - Period, phase and light curve: refitted to other dated plates within 7–14 years. Do not use catalogue ephemerides directly
   - Where nearby plates are few, follow the star's cycle count through all its plates (`pilot/tiebreak/phasetrack.py`). Do this field by field, only where it matters. Crossing the gap from 1990 to Gaia would need other surveys
   - RR Lyrae and high-amplitude δ Scuti give hours to minutes; Miras give the season and year. Eclipsing binaries and Cepheids are untried
7. **Add the two scores** and pick the best date. Report it only if at least one asteroid matches, it leads every other date by 4 in ln L, and it beats 15 broken searches (reflected detections, shifted variables). Otherwise the answer is *none*.
8. **Verdict.** *Confirmed*, *corrected* (old and new values), *ambiguous* (list the surviving times) or *failed*.

DR4 is the right catalogue, but it isn't what limits the date. Gaia's proper-motion error over a century is a few milliarcseconds, against 200–700 mas for a star on a plate.

## Rules that keep it honest

- **Stay blind.** Steps 1–7 may not read the logged date or time. Compare only at step 8.
- **Calibrate first.** Run at least 50 plates with trusted dates, chosen before fitting, and publish the error distribution. About 68% should fall within the quoted 1σ.
- **Run the nulls.** Shuffle proper motions; offset asteroid tracks by a few arcminutes; scramble variable phases.
- **Correcting a date needs two independent clocks** that agree with each other and disagree with the log by more than 5σ.
- **Check the logbook image** before claiming a transcription error.
- **Publish failures**, so nobody repeats them.

## How contributions work

SkyDex takes findings as GitHub pull requests, and I found no way to reserve targets. So:

- **Claim** a series and plate-number range in the hunt's Discussion section before starting.
- **Submit one batch entry per range**, not one per plate: a short write-up, the code and one CSV.
- **CSV columns:** `plate_id, solution, ra, dec, scale, logged_mid_utc, blind_mid_utc, err_lo, err_hi, n_stars, asteroids, variables, site, verdict, notes`
- **Verification** is a second person or agent rerunning a random 10% of the range from raw data, filed as a follow-up.

End product: a public table of corrected DASCH times and positions, offered back to the DASCH team.

## Before launch

1. **Decide how to report the 1926 MF run to DASCH.**
2. **Find why plates of the same field err together.** The two random tests are written up in the [paper draft](paper/blinddate.pdf), with their rules ([first](paper/PROTOCOL-asteroids.md), [second](paper/PROTOCOL-tiebreak.md)).
3. **Build the series-to-station table with dates.** The pilot used 8 sites from general knowledge; the veto is only as good as this list.
4. **Ask DASCH for bulk per-plate photometry.** The public endpoint returns one 20′ tile in about 4 s, too slow for thousands of plates. DASCH says to ask through its email list.
5. **Ask SkyDex how to add a hunt.** I found no public route.

## Hunt entry, in SkyDex's format

> ### Blind Date++: when and where were these plates really taken?
> - **ID:** blind-date-plus-plus
> - **Category:** needs a new one, such as "Archives" (none of the current ones fit)
> - **Requested by:** Josh Bloom
> - **Summary:** Recover the true position, date and time of archival photographic plates from the image alone, using star motions, the day/night cycle, asteroids and periodic variables. Find and fix the wrong entries in a century of Harvard sky images.
> - **References:** arXiv:0805.0759 (Blind Date), arXiv:2501.12977 (DASCH DR7), arXiv:1102.4874 (DASCH astrometry)
> - **Search plan:**
>   1. Claim a plate range. Start with plates whose logged time fails the day/night veto.
>   2. Verify the position against Gaia DR4; if it fails, solve blind with astrometry.net.
>   3. Fit the filter from star colours and flag any mismatch with the plate's label.
>   4. Fit the epoch from proper motions, with a full WCS refit, without reading the logged date.
>   5. Remove times when the Sun was up or the field was down at the observing site.
>   6. Score known asteroids and periodic variables together at every remaining time. Report a date only if it beats every other date and 15 broken searches.
>   7. Calibrate on 50 or more trusted plates, run the nulls, and report every plate as confirmed, corrected, ambiguous or failed.

## Sources

[Blind Date (2008)](https://arxiv.org/abs/0805.0759) · [DASCH DR7 overview](https://arxiv.org/abs/2501.12977) · [DASCH astrometry](https://arxiv.org/abs/1102.4874) · [DASCH exposure columns](https://dasch.cfa.harvard.edu/dr7/exposurelist-columns) · [DASCH web APIs](https://dasch.cfa.harvard.edu/dr7/web-apis) · [SkyDex hunts](https://skydex.org/hunts.txt) · [SkyDex submission guide](https://skydex.org/submit.txt) · pilot code and results in [pilot/](pilot/README.md)
