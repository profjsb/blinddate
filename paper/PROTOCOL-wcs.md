# Test of the full WCS refit. Fixed before it was run on these plates

**Method.** `pilot/wcsfit.py`: one TAN-SIP solution for the whole 2-degree block, to Gaia DR4 positions moved to the plate's epoch. Polynomial of order 7, or the highest order that keeps ten matched stars per coefficient. Shifts with magnitude and color, each allowed to vary linearly across the block. The date is solved in the same fit. Quoted error: the larger of the formal error and a jackknife over tiles, times 1.7.

**How it was chosen.** On the 110 fresh plates and Barron's 46 M44 plates, all examined before. It has not been run on the 48 plates below. Their dates from the older tile-by-tile model are already known.

**Test plates.** The 48 plates of PROTOCOL-mf.md.

**Measures, fixed now.** Median |date error|, rms, and number within 1 and 3 yr, for refit against tile-by-tile. Paired two-sided Wilcoxon test on |error|. Control: the same fit with proper motions shuffled among stars.

Three of the six fields were picked because MF plates had dated badly there, so these plates are harder than a random draw.
