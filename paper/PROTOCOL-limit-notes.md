# Notes on the 30-plate test, written before scoring (2026-12-24)

The rules in `PROTOCOL-limit.md` are unchanged. Two things came up while the data were prepared.

1. **No filter for three plates.** rb16208, b65424 and b67427 (field 166.04 -13.27) have no measured filter: Gaia's synthetic-magnitude table holds only 341 stars there (1,100 to 11,700 in the other fields), too few in the small star tiles. A repeated query returned the same 341, so nothing was lost in the download. The frozen code (`ltcomb.py`, line 9) takes a plate without a measured filter as blue, 430 nm. That stands as the main result. The rules also say that a failure at any step counts as "no answer", so the result is given a second time with these three plates set to "no answer".
2. **No star-motion date for bm01114.** It counts as "no answer".

All 18,084 star tiles, all Gaia lists and all light curves arrived; failed downloads were repeated until complete, before any score was computed.
