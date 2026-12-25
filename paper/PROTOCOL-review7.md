# Checks for the seventh review: rules written before each was run (2026-12-25)

All use plates already dated, so they are checks, not new blind tests. Each is reported whichever way it comes out. The scores of Tests 1-5 in Table 2 stay as first scored.

1. **Every minute instead of 25 candidates (W1).** The real and the 15 broken searches of the 149 dated plates are scored at every minute of the window that passes the night limits, at all three sites, with no candidate list. Same strictly blind curves (interpolated between their 10 min steps, as in the refinement), same random shifts. Reported: outcomes that change, and changes of peak and lead.
2. **Rival times in the same night (W2).** From the same minute-by-minute scores, for every reported plate and for the three demonstrations (chain of the sixth review): the lead over all times between 1 and 6 hr from the best, and the 95% set of times within 6 hr of it, normalized over those 12 hr.
   *Verdict:* where the lead inside the night is below 4, the rule is to report the night and not the time. This is adopted from now on; the paper says how many reported plates it affects, and whether the time given was right. Also reported: how often the logged time lies in the 95% set.
3. **What "right night" means in practice (W3).** For all right dates of the final pipeline: how many lie within 5, 10, 20, 30, and 60 min of the log.
4. **One configuration for Tests 2 and 3 (W5).** Test 3 is scored with exactly the configuration locked for Test 2 (asteroids and pulsating stars, no eclipsing binaries, no saturation cut), strictly blind. The pooled rate of the paper is replaced by the result.
5. **Date-free accuracy of the epoch benchmarks (W7).** Median error, numbers within 1, 2, and 3 yr, and coverage on the 46 M44 and 80 held-out plates from the date-free starting map (fits made for the third review), beside the published ones.
6. **Variable stars on equal terms (W8).** The 90 plates of Tests 3-5, the same nine transformations of the detections (three reflections, six displacements) for both arms, one broken search for each, so nine controls on both sides. Curves are shifted only in the arm with variables, using the first of the five stored draws; the other four draws show the spread. Also without any control (lead and match only).
   *Verdict:* these numbers replace those of the sixth review in the text.
7. **What else could differ on moonlit nights (W9).** The ratio of logged to expected exposures within 30 deg of a Moon more than 90% lit is recomputed with comparison nights limited to (a) the Sun below -18 deg on every night compared and (b) nights on which the same plate series logged at least one exposure in our lists, which stands in for clear weather and a working telescope. If the ratio stays below 0.2 in both, the association stays as described; the claim that only the Moon differs goes in either case.
8. **Does DASCH use the logged date to identify stars? (W6)** Read from its own light curves: whether the catalog positions it compares with move with the logged date. Then the share of stars on our plates whose proper motion is large enough (over 0.1 and 0.3 arcsec per yr) for a date wrong by 10 yr to matter to a match.

**Outcomes (2026-12-25).** Outputs are in `pilot/results/review7/`.

1. No outcome changes on 149 plates. Peak up by at most 0.60, lead changed by at most 0.8.
2. One of 67 right dates (rh08069) has a lead below 4 inside the night (2.8); its time was right to 20 min. The added condition for the time is adopted from now on. The 95% set within 6 hr is 22 min long in the median and contains the log on 60 of 67. The demonstrations lead by 25, 18, and 58 inside the night.
3. Of 67 right dates, 33 lie within 5 min of the log, 60 within 10, 66 within 20, all within 30 (largest 26.9).
4. Test 3 in the exact configuration of Test 2: 18, 0, 12. Pooled 29 of 60, as published.
5. Date-free: M44 0.35 yr (0.34), 44 within 1 yr either way; held out 0.94 yr (1.00), 77 within 3 yr (76).
6. Nine controls on both sides: 31, 0, 59 without variables and 39, 0, 51 with them (39 or 40 with other draws); eight fields up, one down, p = 0.035 (0.008-0.035).
7. Ratio 0.016 as published, 0.015 in full darkness, 0.068 on nights with another exposure of the series. The association stays; "only the Moon differs" is gone.
8. DASCH's catalog positions follow the logged date exactly (97 stars), so its star identification does use the date. 0.26% of the stars our plates can show move more than 1 arcsec in 10 yr. **The paper had said that neither remaining input uses the logged date directly; that was wrong and is corrected.**
