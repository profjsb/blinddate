# Checks for the third review: rules written before each was run (2026-12-25)

All apply to plates already dated, so they are checks, not new blind tests. Each is reported whichever way it comes out. The scores of Tests 1-5 in Table 2 stay as they were first scored; if either check changes an outcome, the paper says so beside them.

1. **Exposure averaging (W3).** A plate records the light of its whole exposure, while the frozen code compares its magnitudes with the template at one instant. The dated plates of all five tests and the three demonstration plates are rescored with exposures averaged on both sides:
   - *Template.* Every magnitude used to fit a light curve is corrected for the average over its own exposure: flux averaged over [t - T/2, t + T/2] around the logged mid-exposure, minus the instantaneous template value. The fit is repeated three times with the correction updated. Periods, harmonics, selection cuts and robust weights are the frozen code's.
   - *Plate.* The prediction at trial time t is the template's flux averaged over the plate's own exposure, centered on t.
   - *Lengths* come from DASCH's exposure lists. A magnitude whose plate is not in the lists on disk takes the median length of its plate series (of all plates if the series has none).
   - *Comparison.* Same plates, same strictly blind light curves, same random draws, with and without the averaging. Reported: outcomes that change; plates whose best night changes; the change of the lead; the largest and the median change of a predicted magnitude, by type of star.
   - The check must first recover a known light curve from simulated exposures of mixed length.
   - *Changed after the simulation, before the run on the test plates (one plate, rh12818, had been run to try the code):* for detached binaries (EA) the correction is applied to each of the six eclipse widths separately and the best-fitting width is kept. With one width at a time carried forward, a simulated eclipse that starts too wide stays too wide.
2. **Date-free starting map (W2).** Every plate dated with the final star-motion fit (46 of Barron et al., 80 held-out, 150 of Tests 1-5) is matched to Gaia from nothing:
   - *Input:* raw scan pixels and instrumental brightnesses, the plate series' scale (to 5%), and the approximate field center. Rotation, mirror image and offset are found by the match. No DASCH sky position is read.
   - *Catalog positions* are Gaia's own, with no motion applied (the catalog's own epoch, 2017.5), the same for every plate, so the seed cannot carry a date. The seed is a cubic map, as before.
   - Then the frozen fit runs unchanged, and so does the rest of the method, end to end, on the plates of Tests 1-5: new windows, new asteroid lists, strictly blind light curves, new control searches (their random shifts are drawn anew because the windows differ).
   - Reported: plates that cannot be matched; changes of the fitted epoch (median, largest, number above 0.1 yr); windows that lose the logged date; outcomes that change. The demonstration plates are redone only if their epoch changes by more than 0.1 yr.
   - If the match fails on a plate, it counts as undated, not as unchanged.
   - What the wording becomes: if no wrong date appears and no window loses its date, the paper says the sequence is blind and gives this run as the evidence. Otherwise it says the pipeline uses a starting map that may depend on the date.
3. **Night limits at the plate's own site (W1).** The share of logged exposures outside the limits at their own observatory, next to the share outside them at all three. The site is the hemisphere of the plate series, with Arequipa before 1927.3 and Bloemfontein after. Series whose exposures do not settle the hemisphere are reported apart.
4. **Reach map (W4, W5).** Recomputed with V_lim = min(m_lim - 1.9, 15.5). Variable stars play no part in the map.
5. **Sky survey (W10, W11).** Accuracy and coverage against corrected dates, and on plates not used in tuning.

**Outcomes (2026-12-25).** Outputs are in `pilot/results/review3/`.

1. Totals unchanged (67 right, 1 wrong, 82 inconclusive). Two outcomes change: b70067 right to inconclusive, a20487 inconclusive to right. Best night differs on 10 of 149 plates. Demonstrations keep their final times. The simulated light curves are recovered (template error halved).
2. All 276 plates matched and dated (one, bm01114, for the first time). Epoch the same to 0.001 yr on 205 of 275, above 0.1 yr on 21, largest 40 yr on the unconstrained rb02022. No window loses its date. End to end: 69 right, 0 wrong, 81 inconclusive; the three changes are all in Test 1, whose first windows came from the tile model. The paper therefore calls the sequence blind and gives this run as the evidence. The joint fit of the three demonstration plates changes by 0.01 yr at most (i30090 0.010, the others below 0.001), so they were not redone; their windows in the paper come from the tile model.
3. Outside the limits: 0.35% at all three sites (59 of 16,952), 0.55% at the plate's own (92 of 16,767).
4. A 6 by 5 degree plate never exceeds 79%; depth stops helping at m_lim = 17.4.
5. Corrected dates: median error 0.23 yr, 97.3% within 1 yr. 221 of the 1279 test plates were also used in tuning; on the other 1058 the median error is 0.23 yr, 97.1% within 1 yr. A first count of 203 shared plates missed the tuning cutouts that had no saved fit.
