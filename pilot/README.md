# Blind Date++ pilot code

Exploratory scripts behind the numbers in [../blind-date-plus-plus.md](../blind-date-plus-plus.md). 

The scripts read and write their data in the folder named by `BLINDDATE_DATA`; [../data/README.md](../data/README.md) says how to fill it. `bdpaths.py` handles the paths. Folders on the command line are relative to that folder: `.` is the folder itself, `rnd`, `tb` and `nw` are the three random tests. The first scripts (`fetch.py`, `pmfit.py`, `astfetch.py`, `rrl.py`) use its subfolder `web`, and `pmfit_grid.py` uses `grid`, unless told otherwise.

Main inputs of the first scripts, all in the data folder:

- `gaia4.csv`: Gaia DR4 `gaia_source`, 1.5 deg cone at RA 130.1, Dec 19.67, G < 15.5 (source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp)
- `web/e_<ra>_<dec>.json`: DASCH `queryexps` responses at 16 sky positions, for the veto scripts
- `plates.txt`: the 22 test plates (copy in this folder)

| Script | What it does |
|---|---|
| `fetch.py` | Star tiles (DASCH `platephot`), asteroid predictions (JPL), RR Lyrae light curves |
| `pmfit.py` | Blind proper-motion epoch, 6 tiles per plate, with magnitude and colour terms and a shuffled-motion null |
| `grid.py`, `pmfit_grid.py` | Same fit over a 2 x 2 deg grid of tiles |
| `daynight_veto.py`, `fa_series.py` | Logged times that no Harvard-era site could have observed; breakdown of the FA series |
| `astfetch.py`, `asteroid_clock.py` | Asteroid recovery and clock offsets (inputs typed in from `results/astf.out`) |
| `fa_ast.py` | Asteroid test of flagged FA plates (inconclusive) |
| `rrl.py` | SU Dra and RR Gem as clocks |

**Paper figures:** the current scripts and their data are in [figures/](figures/README.md). The `fig*.py` files in the other folders are older unless noted.

## Barron et al. (2008) comparison and passband fit

These take the data folder (`.`) as the first argument.

| Script | What it does |
|---|---|
| `barron_extract.py` | Reads true dates, estimates and error bars from the paper's vector Figure 6 (arXiv source) |
| `barron_match.py` | Matches those dates to DASCH plates scanned before May 2008 |
| `barfetch.py` | Star tiles for the Barron plates (36 each) and the filter-test plates (16 each); retries on rate limits |
| `epoch_joint.py` | Joint date fit from raw pixels. Final settings: `epoch_joint.py <data> <out.json> -modeC <plates>`. Options: `-box0.45` (0.9° field), `-sky` (DASCH positions), `-null` (scrambled motions) |
| `barron_compare.py` | Plate-by-plate comparison, written to `results/barron_comparison.csv` |
| `plate_labels.py` | Telescope, class and comment for each plate from Starglass |
| `passband.py` | Effective wavelength per plate; final table in `results/passband.csv` |
| `figures.py` | `results/barron_and_passband.png` (takes the results folder and output path) |

Extra inputs, also in the data folder: the arXiv source of 0805.0759; `bar/g4.csv` (Gaia DR4, G < 17.5, 1.7° cone); `bar/gspc.csv` (Gaia DR3 temperatures and synthetic UBVRI, G < 15.5, 1.6° cone).

## Fresh-plate test, blind asteroid dates and paper figures (`fresh/`)

Rules were written first, in [../paper/PROTOCOL.md](../paper/PROTOCOL.md). Results are in `results/fresh/`. Most scripts take the data folder (`.`) or the folder of one test (`rnd`) as the first argument.

| Script | What it does |
|---|---|
| `pick50.py`, `pick30.py` | Draw the two random samples |
| `freshfetch.py`, `freshgaia.py` | Star tiles, and Gaia DR4 per field with row counts checked |
| `run50.py`, `pool.py`, `summ50.py` | Unmodified `epoch_joint.py` on every plate; the pooled-tile variant; summary (`res50.csv`, `res30.csv`) |
| `astprop.py`, `astrefine.py` | Orbits back to the window; re-anchored to JPL Horizons at mid-window |
| `refcheck.py`, `asttest.py` | Checks against Horizons (final positions agree to better than 0.4") |
| `astmatch.py` | Blind asteroid search, with reflected-field controls (`mirror`, `flip`, `rot`) |
| `varfetch.py`, `varclock.py` | Light curves from other plates; variable-star clock |
| `stages.py` | Star motions, night comb, variables, asteroids in sequence |
| `density.py`, `vsxget.py` | Asteroids and variables per square degree |
| `fig*.py` | Earlier paper figures; `figdens.py` still makes Figure 12 |

The second sample used `run50.py` and `pool.py` with `sample2.json` in place of `sample.json`.
Extra needs: numba.

## Random-plate test of the asteroid clock (`fresh/`)

Rules were written before any plate was drawn: [../paper/PROTOCOL-asteroids.md](../paper/PROTOCOL-asteroids.md). Per-plate results: `results/random/random.csv`.

| Script | What it does |
|---|---|
| `pickrnd.py`, `rndsetup.py` | Draw 30 plates at 10 random positions near the ecliptic; lay out folders |
| `rndfetch.py`, `gaiatiles.py` | Plate detections; Gaia in small cones for a crowded field |
| `rndwin.py` | Search windows from the star-motion fits (`run50.py`, `pool.py`) |
| `rndprop.py`, `rndcheck.py` | Asteroid orbits for all plates, tied to JPL Horizons every 10 years; accuracy check |
| `rndmatch.py`, `rndrun.py` | Blind search at three possible sites with the night comb, plus three controls per plate |
| `regress.sh` | Checks that `rndmatch.py` reproduces the three M44 answers |
| `rndscore.py` | Applies the answer rule and scores the sample |
| `rnddiag.py`, `rndcount.py` | After the fact: why plates failed, and the corrected asteroid count |
| `figrnd.py`, `figband.py` | Earlier paper figures, now replaced |

## Full WCS refit and the MF question (`wcsfit.py`, `mf/`)

`wcsfit.py <data> <out.json> [-orderN] [-fits <dir>] <plates>` refits a plate's coordinate solution to Gaia DR4 at the plate's own epoch, with the date as one of the unknowns. `-fits` writes a TAN-SIP header per plate. It replaces `epoch_joint.py` as the star-motion method. The first asteroid test used the older windows; the tie-breaker test below uses these.

Rules, written before each draw: [MF comparison](../paper/PROTOCOL-mf.md), [first refit test](../paper/PROTOCOL-wcs.md), [second refit test](../paper/PROTOCOL-wcs2.md). Results are in `results/mf/`.

| Script | What it does |
|---|---|
| `offaxis.py`, `mfvar.py`, `mfres.py`, `mfdiag.py`, `mfmech.py`, `mfblend.py`, `mfshare.py` | First look at the nine MF plates: distance from center, extra fit terms, residuals, blending, offsets shared between plates |
| `mfpick.py`, `mfrun.py` | Draw the 48 comparison plates; tile model and the fixed comparisons |
| `wall.py`, `wtest.py`, `wnum.py` | Refit on all older plates and on the 48; paired test; numbers for the paper |
| `w2pick.py`, `w2score.py` | Second refit test: fine-scale and shallow plates |
| `figwcs.py` | Earlier paper figure on plate scale, now replaced |

## Variables as a tie-breaker, and the MF clock error (`tiebreak/`)

Rules, written before the draw: [PROTOCOL-tiebreak.md](../paper/PROTOCOL-tiebreak.md). Result on 30 new plates: 11 right, 0 wrong, 19 no answer. Results are in `results/tiebreak/`. The scripts have scratch paths from the original run, so check paths before rerunning. `passband.py`, `wcsfit.py`, `rndprop.py` and `rndmatch.py` (elsewhere in this folder) are also needed.

| Script | What it does |
|---|---|
| `tbpick.py`, `tbvars.py`, `tbband.sh` | Draw the plates; light curves of their variables; Gaia synthetic magnitudes |
| `gaiaretry.py`, `gaiasplit.py` | Finish Gaia downloads that failed, each checked against its star count |
| `tbfilter.py`, `tbwin.py` | Filter of each plate; date window from the WCS refit |
| `varclock2.py`, `tbcomb.py`, `tbrun.py` | Variable score; asteroid and variable scores added, with the broken searches |
| `tbscore.py`, `tbextra.py`, `tbcount.py` | Scoring by the rules; checks made afterwards; asteroids predicted at the logged times |
| `phasetrack.py`, `varclock3.py`, `ptcomb.py`, `ptrun.py`, `ptgaia.py` | Second analysis: follow each star's cycle count through all its plates, and on to Gaia |
| `tbcolor.py`, `tbdamon.py` | How much variables swing on yellow and red plates; dating those plates |
| `siteshift.py`, `mfshift.py`, `mfcheck.py`, `mfchecktb.py` | The 1926 MF run: visibility from each station, clock shift from RR Lyrae stars, single plates |
| `mflist_fetch.py`, `mfshift2.py`, `mflist.py`, `mfcont.py`, `mfodd.py` | List of the 899 affected plates: DASCH records, variable-star test in all fields, corrected times and evidence, gaps in the series, plates that needed a closer look. The list is `results/mf/mf1926_corrected_times.csv` |
| `figflow2.py`, `figtie.py`, `figshift.py` | Earlier paper figures; `figtie.py` still makes the left half of Figure 13 |

## Eclipsing binaries (`eclipsing/`)

Added after the tie-breaker test. Rules, written before any eclipsing binary was scored: [PROTOCOL-eclipsing.md](../paper/PROTOCOL-eclipsing.md). On the same 30 plates: 15 right, 0 wrong, 15 no answer. Because those plates had been scored once already, this is not a second blind test. Results are in `results/eclipsing/`. Paths are from the original run; `varclock2.py` and `tbscore.py` from `tiebreak/` are needed.

| Script | What it does |
|---|---|
| `ebget.py`, `ebvars.py` | Eclipsing binaries in each field from VSX; selection; DASCH light curves |
| `ebclock.py` | Fitted light curve (flat with two dips for detached pairs) and score at each time |
| `ebcomb.py`, `ebrun.py` | Asteroids, pulsating stars and eclipsing binaries added, with the broken searches. Scored by `tbscore.py` |
| `ebcheck.py`, `pulgain.py` | How much one star of each kind says at the logged time |
| `ebshift.py` | Clock shift of the 1926 MF plates from eclipsing binaries, with and without light-travel time |
| `stageseb.py`, `stageseb.sh`, `figeclipse.py` | The three example plates; figure of their eclipses |
| `scnc2.py` | Why S Cnc misleads: overexposed on deep plates |
| `mf10594.py` | A plate whose 19 eclipsing binaries cannot decide |
| `allsky.py`, `density2.py` | Complete VSX lists and corrected densities; these replace `vsxget.py` and `density.py`, whose δ Scuti list was cut off at 400,000 rows |

## Brightness limit and the third random test (`limit/`)

Rules, written before the draw: [PROTOCOL-limit.md](../paper/PROTOCOL-limit.md); notes on the data, written before scoring: [PROTOCOL-limit-notes.md](../paper/PROTOCOL-limit-notes.md). Result on 30 new plates: 18 right, 0 wrong, 12 no answer. Results are in `results/limit/`.

| Script | What it does |
|---|---|
| `satlim.py`, `figlimit.py` | How far above the plate limit DASCH magnitudes can be trusted (6 mag), and its figure (Figure 11) |
| `ltpuls.py`, `lteb.py` | Variable-star clocks with the limit |
| `ltcomb.py`, `ltrun.py` | The full method with its broken searches |
| `lpcomb.py`, `lprun.py` | The same without eclipsing binaries |
| `ltdiff.py` | What the limit changes on the 60 earlier plates |
| `nwpick.py`, `nwebget.py`, `nwebvars.py`, `nwchain.sh` | Draw the 30 plates and prepare their data |
| `tbscore.py`, `nwreport.py` | Scores and the planned comparisons |
| `fignew.py`, `figflow2.py` | `fignew.py` makes the right half of Figure 13; `figflow2.py` made the earlier flow chart |

## 3,000 random DSS-I images (`dss/`)

Rules, written before the sample was looked at: [PROTOCOL-dss.md](../paper/PROTOCOL-dss.md) (dates) and [PROTOCOL-dss-time.md](../paper/PROTOCOL-dss-time.md) (header times). Results are in `results/dss/`. The scripts expect the working folder they were written in; the checksums in `frozen*.sha` are for those copies. The plate lists used as outside records are not copied here: VizieR VI/25, the UK Schmidt catalogue (`ukst_catalogue.lis`, ROE) and MAST's `SurveyPlateListLatest.csv`.

| Script | What it does |
|---|---|
| `dssget.py`, `dssgaia2.py`, `dsssample.py`, `dsschain.sh` | Draw positions, fetch images and Gaia stars, take the first 3,000 with an image, run both frozen stages |
| `dssfit.py`, `dssshow.py`, `dssplates.py` | Date from star motions; report by image and by plate |
| `dssast.py`, `dsstrail.py`, `dssoff36.py`, `dssday.py`, `dsstime.py` | Asteroid trails within 36 h of the header time |
| `dssconfirm.py`, `dsshorizons.py` | Extra cutouts from flagged plates; JPL Horizons check of ten asteroids |
| `dsslabel.py`, `dssukst.py`, `dssalt.py`, `dssmast.py` | After the frozen runs: comparison with the UK Schmidt catalogue and MAST's list, and asteroids at the disputed dates |
| `dssfinal.py`, `figdss.py` | Final counts and a first figure, whose axis cut off three of the wrong plates. The paper figure is `../figures/survey.py` |

## Exposure time from asteroid trails (`trails/`)

First look, on asteroids already identified on dated plates. Trail length divided by predicted speed gives the exposure.

| Script | What it does |
|---|---|
| `trpos.py`, `trcut.py` | Position and predicted motion of each identified asteroid; DASCH cutouts |
| `trfit.py` | Fits the trail as a smeared star image, with the same fit on ordinary stars as a control. Does not use the logged exposure |
| `trscore.py` | Comparison with the log under the rule set before the full run: 17 plates, no correlation with the log (`results/trails/preset_rule.txt`) |
| `trpost.py` | After-the-fact version: asteroids at 25 arcsec/h or faster, no limit on the false trails of stars. 19 plates, typical error 17 min (`results/trails/speed_cut_posthoc.txt`). Needs a test on new plates |
| `trang.py` | Checks the direction of motion: on the 27 best-measured fast trails the fitted angle agrees with the predicted one to 9° (median) |
| `trdrift.py`, `trdrift_score.py` | Allows for drift of the telescope, from the shapes of the stars. Fits 23 of 30 plates better, but barely improves the exposure times |
