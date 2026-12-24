# Are the times in DSS-I headers right? Rules fixed before any asteroid was sought in the main sample (2026-12-24)

Second stage of [PROTOCOL-dss.md](PROTOCOL-dss.md).

**Why.** The date cannot be found blindly from asteroids here. A 30′ image near the ecliptic sees about 1,000 crossings of known asteroids within its star-motion window, and one matching trail is not enough to choose among them. But one trail is enough to test a *logged* time, to minutes.

**What the design images showed.** 111 images within 15° of the ecliptic with an asteroid in reach (seeds 20270101 and 20270103). On the POSS-I red plates, 14 trails matched about 24 h *after* the logged time and 4 at the logged time; chance would give 0.3 in each. On the southern plates 20 matched at the logged time and none a day later. It looks as if many POSS-I headers give the local evening date with a Universal Time.

## Test on the 3,000 images
- **Images:** those of the main sample within 15° of the ecliptic, with a star-motion date (used for the coordinate solution only) and a readable DATE-OBS.
- **Asteroids:** JPL orbits, H < 15.5, predicted V < 18.7, trail of 10″ or longer. Every time within ±36 h of the logged time is tried (`dssast.py -log`, `dssoff36.py`).
- **A match:** a detection more than 3.5″ from any Gaia star, within 3″ of the asteroid's track, within 12° of its direction, with a length within 30% (or 5″) of the prediction.
- **Windows:** offsets of −26 to −22 h, −2 to +2 h and +22 to +26 h. Matches at all other offsets give the chance rate.
- **Main question:** are there more POSS-I matches in the +24 h window than chance gives (Poisson)? The southern plates and the −24 h window are the controls.
- **By plate:** a plate counts as "a day early" if all its matches in the three windows are near +24 h, and "as logged" if all are near 0. Reported: the share a day early, with a 95% interval. "Confirmed" means two different asteroids within 0.25 h of each other.
- **Time format:** the offsets are compared with four readings of the header: start or middle of the exposure, and hh:mm or hh.hh (some POSS-I headers have minutes above 59). The smallest scatter wins; this is descriptive.
- **Outside check:** for ten confirmed or bright matches, positions from JPL Horizons at the corrected time and at the logged time.

**Expected:** a clear excess at +24 h on POSS-I (p < 10⁻⁶), about 70% of its plates a day early, and none in the south.

Code frozen with this file: `dssast.py`, `dssoff36.py`, `dsstrail.py`, `dssday.py`.
