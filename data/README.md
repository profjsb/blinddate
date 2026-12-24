# Data

The raw data are not in the repository. They go in a folder of your choice, named by the environment variable `BLINDDATE_DATA`; every script reads and writes there.

```bash
export BLINDDATE_DATA=$HOME/blinddate-data
```

```bash
python3 data/download.py
```

This needs Python 3.9 or newer and `curl`. It fetches about 6 GB in 80,000 files, and only what is missing: files that are already there are compared with the manifest, never fetched again and never overwritten. You can stop it and start it again. The Harvard server handled about five requests a second for us, so allow several hours for everything. To fetch less, name one or more sets:

| Set | Files | Size | What it is |
|---|---|---|---|
| `m44` | 6,286 | 0.49 GB | Praesepe plates of Barron et al., the three example plates, variable-star and asteroid catalogues |
| `fresh` | 2,936 | 0.15 GB | The first fifty and thirty plates away from Praesepe |
| `rnd`, `tb`, `nw` | 60,913 | 1.52 GB | First, second and third random tests |
| `eb` | 2,233 | 0.70 GB | Eclipsing binaries |
| `dss` | 4,550 | 2.77 GB | First-generation Digitized Sky Survey |
| `mf`, `w2` | 2,880 | 0.17 GB | The MF telescope test and the camera-distortion test |

Most sets also need `m44`, which has the catalogues. `mf` and `w2` use star lists from `fresh` and `rnd`.

Other options: `--check` only reports, `--only 'show/cut/*'` picks files by path, `--replace` fetches files that differ from the manifest, `--list` lists the sets.

## The manifest

`manifest/*.tsv.gz` lists every expected file with its size, its SHA-256 and the request that produced it. There are five kinds:

| Kind | Meaning |
|---|---|
| `fetch` | Downloaded from a public archive |
| `local` | Put together by `download.py` from fetched files |
| `seed` | Small lists that say which plates and positions are studied. Copies are in `seed/` |
| `link` | A link inside the data folder |
| `made` | Written by the scripts in `pilot/`. Not downloaded; the hash is there for comparison (`--check --made`) |

Some archives never give the same bytes twice: they write today's date into the file, or return rows in another order. For those the manifest has a second hash of the content alone (see `content.py`), and either one counts as a match.

Archives also change. VSX is updated often, and so are the asteroid orbits. If an answer no longer matches, the new file is kept, listed in `downloads.tsv` in the data folder, and counted as "newer". Results based on it can then differ slightly from the paper's.

## What is not downloaded

- **Results of the analysis**, about 14 GB, mostly in `rnd/show`, `tb/show` and `nw/show`. The scripts in `pilot/` make them.
- **Sky-survey images more than 15° from the ecliptic.** They were deleted after their stars had been measured, so there is no hash for them. `pilot/dss/dssget.py dss/main 20270102 3150` fetches and measures them again.

## Files

`download.py` is the command, `sources.py` has one function per archive, `content.py` the content hashes, and `test_data.py` the tests (`python3 -m unittest discover data`). `build_manifest.py` rebuilds the manifest from a complete data folder.
