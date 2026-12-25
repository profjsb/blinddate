# DASCH's times for the 1926 MF plates, as served on 25 December 2026

The logged times of plates mf10104 to mf11002 are 6.51 hours too early (Section 5 of the paper). DASCH may correct them one day. This folder keeps what the archive returned before any correction, so that the error and our correction can still be checked.

Retrieved 2026-12-25, 14:40 to 14:47 UTC, from DASCH Data Release 7 through the Starglass API, for plates mf10050 to mf11060: the affected run and about 55 plates on each side. `pilot/review/daschsnap.py` made it.

| File | Content |
|---|---|
| `times.csv` | One row per exposure: the time in the catalog record, `DATE-OBS` in the FITS header (first exposure only), the mid-exposure in the image metadata, the source DASCH gives for it, the exposure length, the listed site and its coordinates, and when we fetched it |
| `plates.jsonl.gz` | One line per plate: the full catalog record, the full image metadata, and every card of the scan's FITS header. Nothing is left out except the signatures in download links, which expire |

46 of the 1,011 plates have no FITS header, mostly because they were never scanned.

SHA-256:

```
18c4a3216c377fa9da8550415b6afa133ff11f9201fec019433a351c4ab1d968  plates.jsonl.gz
bd27c71ba715b130e07fb0de493b25552ac6aba9b2831b54d56ac8cfd1e9b2b5  times.csv
```

Two things to know:

- **Add the correction only to a plate whose DASCH time still equals the logged time in our table** (`../mf1926_corrected_times.csv`). Otherwise it may be corrected twice.
- **Six headers already hold the right time** (mf10272, mf10366, mf10391, mf10399, mf10797, mf10940), while the catalog records of the same plates do not.

The data are DASCH's. Cite and acknowledge DASCH when using them: https://dasch.cfa.harvard.edu/citing/
