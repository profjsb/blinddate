# Replies to the third Valency review

Written 2026-12-25 for review 869a2013 of version d3674b96. **Not posted:** the new version was submitted first, and Hub then stopped taking replies on the old one.

## W1. Night-comb loss is not measured at the actual observatory (addressed)

Agreed, and measured. We recomputed the loss on 16,952 logged exposures with the scale and depth of our test plates (test plates and the mistimed 1926 plates left out). 0.35% fall outside the limits at all three sites, which is the loss for our tests, since they treat the site as unknown. At the plate's own site it is 0.55% of 16,767 exposures (series whose hemisphere is not clear are left out). The relaxed limits would admit another 0.17% and 0.23%. The text now gives both figures and says which search each applies to.

## W2. Strict blindness is not established for the initial astrometric match (addressed)

We replaced the starting map and repeated the work. Raw scan pixels are now matched to Gaia from nothing, given only the approximate field center and the plate scale, with Gaia at the catalog's own epoch for every plate, so the seed cannot carry a date. All 276 plates are matched. The epoch is the same to 0.001 yr on 205 of the 275 dated before and changes by more than 0.1 yr on 21; no search window loses the logged date. We then ran all five random tests to the end from this map: 69 right, 0 wrong, 81 inconclusive, against 67, 1, and 82 before. The three changes are all in Test 1 and come from replacing its older search windows, not from the map. The paper describes the original start plainly, reports the new run, and recommends it. The word "strictly" is gone from that sentence.

## W3. Variable-star likelihood does not account for exposure averaging (addressed)

A fair point that the paper had missed: exposure averaging was not included. We have now tested it, averaging flux over each exposure both in the template fits and in the prediction for the plate. The effect on a predicted magnitude is 0.22 mag in the median for high-amplitude delta Scuti stars (worst case 1.1 mag), 0.04 mag or less in the median for the other types, and zero for Miras. The totals over the 150 test plates do not change (67 right, 1 wrong). One right date (b70067) becomes inconclusive and one inconclusive plate (a20487) becomes right. The paper reports this and says we will average exposures in future work.

## W4. HADS density threshold may not match the pipeline selection (addressed)

The contours of Figure 8b use asteroids only; no variable star enters them, so the HADS threshold cannot affect them. Our text was wrong to say otherwise, and it is corrected. It now also says that the HADS curve of Figure 13 goes down to 0.1 mag while the pipeline uses stars of at least 0.5 mag.

## W5. Deep-image survey forecasts omit the asteroid magnitude cap (addressed)

Correct. The map is redrawn with V_lim = min(m_lim - 1.9, 15.5), so its contours turn vertical at m_lim = 17.4. A 6 by 5 degree plate now never exceeds 79% (we had quoted 80% at 17.4), and stays below 20% at 20-30 degrees from the ecliptic. A field of 5 square degrees never exceeds 20%. The text says that dating small, deep images would need a longer asteroid list, which we have not tested. We have no independent plates on both sides of 17.4 to validate this.

## W6. Four published catalog entries have inconsistent time corrections (disputed)

We checked these four rows in the source of the table, the machine-readable catalog, and DASCH's record. The table prints: mf10370, 06-15 02:45 to 06-15 09:16; mf10496, 07-12 17:16 to 07-12 23:46; mf10740, 09-04 18:07 to 09-05 00:38; mf10981, 10-27 20:07 to 10-28 02:38. Each differs by 390.7 min to within rounding. The values quoted in the review (for example 04:05 for mf10370 and 07-11 16:16 for mf10496) are not in our table, so they appear to be misreadings of the PDF. All 979 rows were compared with the catalog by script (pilot/review/r2stats.py), and mf10370 and mf10981 were also read from the original logbook.

## W7. Specify the passband acceptance and fallback rules in the workflow (addressed)

Section 2.1 now states the rule for every plate: a fit counts as an answer only with at least 40 matched stars and an uncertainty below 30 nm, where the uncertainty is the scaled median absolute deviation of 12 bootstrap resamplings. It then separates the two workflows: the reported tests treated a plate without an answer as blue (430 nm) and used its variable stars; we recommend dating it without them.

## W8. Demonstration light-curve protocol is inconsistent (addressed)

The appendix sentence was left over from an earlier version. The figure and table show the strictly blind reruns, and the appendix now says so. The final times were unchanged.

## W9. The stated convergence rule omits the iteration cap (addressed)

The main text now gives the minimum of 7 and maximum of 30 iterations and says that a fit reaching the maximum is kept, not rejected. That happened once, on b41915, which was still moving by 0.02 yr against an uncertainty of 1.7 yr.

## W10. DSS accuracy metrics use dates known to contain errors (addressed)

We now give both. Against header dates: median 0.23 yr, 96.8% within 1 yr, 70% within 1 sigma, 96% within 2 sigma. Against dates corrected for the seven plates shown to be misdated: median 0.23 yr, 97.3% within 1 yr, 71% within 1 sigma, 96% within 2 sigma, and 99.8% within 3 sigma. We changed "accurately calibrated" to "about right". The six UKST headers that are off by one month are left as they are.

## W11. DSS design and test cutouts are not fully independent by plate (addressed)

Counted: 221 of the 1279 test plates had also supplied a tuning cutout. On the 2446 cutouts from the other 1058 plates, against corrected dates, the median error is 0.23 yr, with 97.1% within 1 yr, 70% within 1 sigma, and 96% within 2 sigma, so the overlap does not flatter the result. The table of misdated plates now says that XE217 first came to light in the tuning cutouts; the other four were not among them.

## W12. Passband fitting is underspecified (addressed)

Section 2.1 now gives the full recipe: a cubic spline with three interior knots, equally spaced between the 2nd and 98th percentiles of the predicted magnitudes, no smoothing penalty (seven coefficients), the robust weight function, a fixed 12 iterations, and the bootstrap uncertainty. The implementation is pilot/passband.py in the project repository.

## C1. Measure violations at the recorded site (addressed)

Done; see the reply to W1. Series whose hemisphere the exposures do not settle are left out of the own-site figure. The all-three-sites figure is kept for searches with an unknown site.

## C2. Test a date-independent initialization (addressed)

Done end to end on all five random tests; see the reply to W2 and the new appendix, "Checks Made in Response to the Third Review".

## C3. Model or test finite-exposure effects (addressed)

Done, for the template fits and the plate alike, with DASCH's listed exposure lengths. The 8-18% of magnitudes without a listed length take the median of their plate series. The correction was first checked on simulated exposures, where it halves the template error.

## C4. Align the density calculation with the pipeline (addressed)

No recomputation is needed: variable stars do not enter the contours. The text that said they did is corrected.

## C5. Align the reach model with the implemented magnitude limit (clarified)

The contours are capped and the changed forecasts are reported. We did not validate them on independent plates on both sides of m_lim = 17.4; the paper says the deep end is untested.

## C6. Reconcile the affected table entries (disputed)

The row-by-row check, allowing for rounding and date rollover, passes on all 979 rows, these four included; see the reply to W6. No entry needed correcting.

## C7. Document both passband decision rules (addressed)

Done in Section 2.1; see the reply to W7.

## C8. Reconcile the demonstration protocol and results (addressed)

Done; the figure and table already showed the strictly blind reruns, and the appendix sentence that contradicted this is corrected.

## C9. State the complete stopping and retention rules (addressed)

Done in the main method; see the reply to W9.

## C10. Report accuracy against verified dates (addressed)

Done, with the header-based results kept beside the corrected ones; see the reply to W10.

## C11. Report plate-level overlap and unseen-plate performance (addressed)

Done; see the reply to W11.

## C12. Specify the photometric fitting procedure (addressed)

Done, with the implementation named here; see the reply to W12.
