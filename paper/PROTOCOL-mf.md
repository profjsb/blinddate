# Why are MF dates off by years? Rules fixed before the draw

**Question.** Seven of nine deep plates from the 10-inch Metcalf Triplet (MF) dated 1.8 yr or more from their logs. In all seven the field lay 6 cm or more from the plate center. In the two good ones it lay within 5 cm. Is the cause the telescope, the distance from the plate center, or the field of sky?

**Sample.** Six fields with MF plates both near and far from center: 83_-5, 315.22_-13.98, 60_0, 94.94_20.21, 255.12_-42.72, 266_-29. From each, drawn at random (seed 20261226), excluding plates already used:

| Group | Telescope | Distance of field from plate center | Per field |
|---|---|---|---|
| MF near | MF | up to 5 cm | 3 |
| MF far | MF | 5.5 cm or more | 3 |
| Other far | other series at 155-205 arcsec/mm | 5 cm or more | 2 |

Where a group has fewer plates, take all of them. Eligibility is as in PROTOCOL.md, with limiting magnitude 15.5 or fainter.

**Model.** The frozen star-motion model (`epoch_joint.py -modeC`), unchanged, with the tile-pooling rule.

**Comparisons, fixed now.**
1. Median |date error| of MF far against MF near (one-sided Mann-Whitney).
2. Median |date error| of MF far against Other far (one-sided Mann-Whitney).
3. Within each field, whether MF far errors share a sign.

**Reading.** Far bad, near good, others good: the lens away from its axis. Near and far both bad: the telescope or its plates. Others bad too in the same fields: the fields, or the catalog there. No difference: the nine-plate pattern was chance.

Any fix found from these plates is exploratory and must be tested on MF plates drawn afterwards.
