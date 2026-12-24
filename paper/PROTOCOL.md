# Fresh-plate test: rules fixed before any result was seen (2026-12-23)

- **Model:** `pilot/epoch_joint.py` exactly as used on the Barron et al. plates (`-modeC`, 36 tiles, 2° × 2°). No code or setting changes.
- **Fields:** the 14 non-M44 census positions. RA 0, Dec −60 is left out because the code does not handle RA wrap-around at 0h.
- **Eligible:** solved exposure, solution 0, logged date present, DASCH limiting magnitude at least 13.0, 2° block fully on the plate.
- **Sample:** 50 plates. 36 fine-scale (205″/mm or finer), 8 medium (205–450), 6 patrol (coarser than 450).
- **Draw:** random, seed 20261223, round-robin over fields so no field dominates.
- **No replacement.** Plates that fail to fit count as failures.
- **Catalogue:** Gaia DR4 to G = 17.5, or G = 16 within 10° of the Galactic plane (download size).
- **Error bars:** formal or jackknife, whichever is larger, times 1.7 (factor from the Barron et al. plates).
- **Headline numbers:** median |error|, rms and failures, for all 50 and for each scale group.

## Addendum: tile pooling (written after the 50-plate result was mostly in, before the second sample was fetched)

The frozen model fails or does badly on shallow plates because each 20′ tile holds fewer than the 14 matched stars it needs. The fix below was written after seeing that, so on the first 50 plates it is **post hoc**. It gets its own unseen test:

- **Rule (star counts only):** median catalogue-matched detections per 20′ tile of 25 or more: 36 tiles, unchanged. Otherwise pool to 9 tiles of 40′ if the median pooled tile reaches 25, else to 4 tiles of 1°. Nothing else changes.
- **Second sample:** 30 new fine-scale plates (205″/mm or finer), same 14 fields and eligibility, none from the first 50, seed 20261224, round-robin over fields, no replacement, failures count.
- **Reported for both samples:** frozen model and pooled model, median |error|, rms, failures, same ×1.7 error bars.
