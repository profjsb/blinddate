# Checks for the sixth review: rules written before each was run (2026-12-25)

All use plates already dated, so they are checks, not new blind tests. Each is reported whichever way it comes out. The scores of Tests 1-5 in Table 2 stay as first scored.

1. **The demonstrations without DASCH positions (W6).** i30090, rh05820, and mc35264 go through the chain used for the test plates in the fifth review: window from the date-free joint fit, our own map over the whole plate, the filter fit on that map, new asteroid lists, all three Harvard sites, strictly blind light curves, 15 broken searches, the final reporting rule. V_lim as before (14.0, 13.7, 15.5). Reported: whether each is dated, the time against the published one, and the 95% set after each clock, computed as in Table 1.
   *Verdict:* if all three are reported on the same night, the caption of Figure 1 keeps "without the logged date" and names this run. If any is not, the claim is qualified for that plate.
2. **Real asteroids in the displaced controls (W2).** For every asteroid detected at the logged time on the 149 dated plates: does its own track come within 12 arcsec of its own detection, moved by each of the six displacements, at any time in the window that passes the night limits? Then all detections of real asteroids at the logged time are taken out and the displaced searches are run again with the same random shifts.
   *Verdict:* the statement that no asteroid can meet its own image is replaced by the measured rate. If the median peak with real detections removed is lower by more than 0.5 in ln L, or an outcome changes, the comparison with the reflected searches is redone with the cleaned ones and reported in place of the old.
3. **A joint model for detected and undetected Miras (W5).** The latent magnitude is the template with its scatter (93%) or uniform over the 6 mag centered on the catalog range (7%); a star of magnitude m is detected with probability Phi((m_lim - m)/0.4). For a detected star the detection factor does not depend on the trial time and drops out, so its likelihood is unchanged. For an undetected one the constant 0.07 becomes 0.07 times the share of the uniform range that would not be detected. All dated plates are rescored. Reported: outcomes that change.
4. **Eccentric detached binaries (W8).** For each EA star the second eclipse may fall anywhere from 0.10 to 0.90 of a cycle after the first (steps of 0.01), at the period found with 0.5. It moves from 0.5 only if chi^2, scaled to the residual scatter, falls by more than 16; the period is then fitted again. All dated plates are rescored. Reported: how many stars move, and outcomes that change.
5. **Variable stars and reported dates (W7).** Paired outcomes on the 90 plates of Tests 3-5 with and without all variable stars, by the final rule. Without variables there are no curves to shift, so the control is nine searches per plate: three reflections and six displacements. Also given with the three reflections alone. Net change per field, with an exact sign-flip test.
   *A first count from saved runs, with the three reflections, was made before this rule was written: 31 right and 1 wrong without variables, 39 and 0 with them.*

For 3 and 4: if a wrong date appears or more than two right dates are lost, the paper says that the results depend on this choice. Otherwise the original treatment stays and the test is reported.

**Outcomes (2026-12-25).** Outputs are in `pilot/results/review6/`.

1. All three demonstrations are reported on the right night (leads 10.9, 42.8, 49.9). Times against the log: +11.3 +- 5.7, -1.7 +- 15.9, -10.2 +- 6.1 min; before, +9.8, -4.2, -5.0. The caption keeps its claim and names this run.
2. Own displaced detection met in 4 of 1212 cases (0.3%), on 3 plates. With real detections removed, no change of the median peak and no outcome changes. The comparison with the reflected searches stands.
3. Joint Mira model: no right date lost, rh09547 (the one wrong date) becomes inconclusive. The scores stay as run; the joint model is recommended for future work.
4. 56 of 453 EA stars move from half a cycle; no outcome changes. The fixed spacing stays.
5. With nine controls: asteroids alone 31 right, 0 wrong, 59 inconclusive; with variables 39, 0, 51. Nine gained, one lost; sign-flip p = 0.016 by field. With three reflections: 31, 1, 58.
