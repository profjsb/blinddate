# Logbook of the 10-inch Metcalf telescope, April to December 1926

Scans of the original record book cover every plate whose time DASCH has wrong (mf10104 to mf11002; Section 5 of the paper). **The scans are Harvard's and are not in this repository.** They are on the Harvard Plate Stacks server, where we fetched them on 25 December 2026:

    http://tdc-www.harvard.edu/plates/mf/logs/12b/   (Book 12)
    http://tdc-www.harvard.edu/plates/mf/logs/13b/   (Book 13)

The number in a file name is the left-hand page.

| File | Shows |
|---|---|
| `mf12b_0000.jpg` | Cover |
| `mf12b_0002.jpg` | Plate 9923, 26-27 November 1925. Headed "Chuquicamata Chile" |
| `mf12b_0030.jpg` | Plate 10104, 4-5 April 1926. Headed "Arequipa". DASCH lists this plate and all later ones at Bloemfontein |
| `mf12b_0032.jpg` to `mf12b_0134.jpg` | The rest of the run |
| `mf12b_0132.jpg` | The plates of 7-8 December follow those of 5-6 November on the same page, by the same observer, with no new place name |
| `mf13b_0002.jpg` | Plate 11003, 13-14 September 1927, the first after the move to South Africa |

"Started" and "Stopped" are local sidereal times. `readings.csv` holds the start times we read for the 35 randomly drawn plates of `paper/PROTOCOL-review.md`, part B, and for all ten plates of December 1926. All 45 equal DASCH's start time when that is turned back into sidereal time with Bloemfontein's longitude (`pilot/review/logscore.py`). So DASCH has the right night and the right sidereal time, and only the longitude is wrong.

`pilot/review/logbook.py` fetches the 56 pages into the data folder (`BLINDDATE_DATA/mfl/logbook`) and compares them with `SHA256SUMS`.

`audit.csv` holds a second set of readings, with the night and the exposure length as well: 40 plates drawn at random from all 899, the ten of December 1926, and three plates that a reviewer asked about (`paper/PROTOCOL-review2.md`, part 7; compared by `pilot/review/r2log.py`).

This folder holds only the checksums and our own readings.
