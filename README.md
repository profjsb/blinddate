# Color Blind Date++

Filter recovery and dating of archival sky images to minutes with star motions, variable stars and asteroids. The idea starts from [Barron, Hogg, Lang & Roweis (2008)](https://arxiv.org/abs/0805.0759).

| Folder | What it holds |
|---|---|
| [paper/](paper/) | The paper, its figures, and the rules written before each test (`PROTOCOL-*.md`) |
| [pilot/](pilot/README.md) | The analysis scripts and their results |
| [data/](data/README.md) | Download script and manifest of the raw data |

## Running it

```bash
pip install -r requirements.txt
```

```bash
export BLINDDATE_DATA=$HOME/blinddate-data
```

```bash
python3 data/download.py
```

The scripts take all data from `BLINDDATE_DATA`. For example, this dates one Praesepe plate from its star motions:

```bash
python3 pilot/wcsfit.py . t.json mc35264
```

Folders and data files on the command line are relative to `BLINDDATE_DATA`; `.` is the folder itself. Figure files are relative to where you are.

Checksums in `pilot/results/*/frozen*.sha` are those of the scripts as they were run for the tests. Those versions are in commit `b91b0a4`; since then their paths have changed, and the shell scripts check for the data instead of waiting for downloads.
