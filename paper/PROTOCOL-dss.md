# Star-motion dates for 3,000 random DSS-I images: rules fixed before the sample was fetched (2026-12-24)

**Question.** Does the paper's star-motion clock, built on Harvard plates, date images from another archive, and can it find wrong dates in that archive's headers?

## Images
- First-generation Digitized Sky Survey from STScI, 30′ × 30′ FITS cutouts: `poss1_red` north of the equator, `phase2_gsc1` south of it. The survey returned for each image is taken from its header (POSS-I E; SERC-J; SERC-EJ; Quick-V; others if they occur).
- **Positions:** random and uniform on the whole sky, seed 20270102. Positions for which the server has no image are passed over. The first 3,000 with an image count. No other exclusion: an image that cannot be dated is a failure.
- The sky holds only about 1,500 such plates, so images share plates. Results are given per image and per plate.

## Method
- Sources from SEP (threshold 1.8σ, 6 pixels, windowed centroids). Gaia DR3 stars from VizieR (RUWE < 1.4), to G = 18.5, 18, 17 or 16 at Galactic latitudes above 35°, 20–35°, 8–20° and below 8°.
- The paper's WCS-and-date fit (`wcsfit.py`, unchanged; order up to 7 with ten stars per coefficient). It starts from the plate solution in the header, for position only. DATE-OBS is never read by the fit.
- One error bar per image: max(formal, jackknife). On the first 84 design images 68% of the errors were within 0.9 of it, so no scale factor is applied. (The Harvard plates needed 1.7.)

## Scoring, once
- **Truth:** the header's DATE-OBS (day). Reported: share of images dated; median error; share within 1 and 3 yr; share within 1σ and 2σ; the same by survey.
- **Control:** proper motions shuffled among the stars.
- **Suspect dates:** an image more than 1 yr *and* 4σ from its header date is flagged. A plate is a candidate header error only if every image on it agrees with the others and at least two are flagged, or if the one image is confirmed by another cutout from the same plate. Each candidate is then checked against outside records before anything is claimed.

## Design sample
150 other random positions (seed 20270101) were used to write the code. On the first 84 images: all dated, median error 0.2–0.3 yr, none worse than 3 yr. Polynomial orders 3, 5 and 7 gave the same accuracy, so the paper's rule was kept.

## Expectation, stated now
Over 97% dated, median error 0.2–0.3 yr, over 97% within 1 yr of the header.

Asteroids and the night comb are a second stage, with rules to be fixed separately. Variable stars are left out: DASCH light curves thin out after 1954, before most of these plates.
