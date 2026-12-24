# Second test of the WCS refit: fine-scale and shallow plates. Fixed before the draw

The 48 plates of PROTOCOL-wcs.md are all deep and at 163-179 arcsec/mm. The refit's largest gains on older plates were elsewhere, so they need their own unseen plates.

**Sample.** Random draw, seed 20261227, from the 24 fields already used away from M44, excluding every plate used before. Fields in random order, one plate per field per pass. Eligibility as in PROTOCOL.md.

| Group | Scale (arcsec/mm) | Limiting magnitude | Plates |
|---|---|---|---|
| Fine, deep | up to 110 | 15.5 or fainter | 16 |
| Shallow | up to 205 | 13 to 15.5 | 16 |

**Method.** `pilot/wcsfit.py`, unchanged since the first test, and the tile-by-tile model with its pooling rule for comparison.

**Measures.** Number dated, median |date error|, rms, number within 1 and 3 yr. A plate with no date counts as a failure.
