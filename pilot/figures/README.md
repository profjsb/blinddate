# Figures of the paper

Each script draws one figure from the files in `data/` and writes `NAME.pdf` and `NAME.png` to `../../paper/figures/`.
Give another folder as the only argument to write there instead.

    python three_plates.py [OUT]

| Figure | Script | Data |
|---|---|---|
| 1 | `three_plates.py` | `three_plates.json`, `cutouts/` |
| 2 | `steps.py` | none |
| 3 | `filter.py` | `filter.json` |
| 4 | `star_motions.py` | `star_motions.json` |
| 5 | `fast_clocks.py` | `tracks.json`, `cutouts/`, `light_curves.json`, `asteroid_times.json` |
| 6 | `random_tests.py` | `random_tests.json` |
| 7 | `when_it_works.py` | `random_tests.json`, `density.json`, `series.json` |
| 8 | `log_error.py` | `log_error.json` |
| 9 | `survey.py` | `survey.json` |
| 10 | `position_scatter.py` | `star_motions.json` |

`common.py` holds the shared style. The scripts print the numbers quoted in the captions.

Figures 11 to 13 keep their earlier scripts:

| Figure | File | Script |
|---|---|---|
| 11 | `limit.pdf` | `../limit/figlimit.py` |
| 12 | `density.pdf` | `../fresh/figdens.py` |
| 13, left | `tie.pdf` | `../tiebreak/figtie.py` |
| 13, right | `full.pdf` | `../limit/fignew.py` |

Needs numpy, matplotlib and astropy.

## Where the data come from

`make_data.py S W` collects `data/` from the raw results. `S` is the working folder of the project, and `W` is the folder
the scripts in `helpers/` wrote to. Both were temporary folders, so `data/` is the lasting copy. The helpers still have
those two paths written in them; change them before running one again.

| Helper | What it computes | Used in |
|---|---|---|
| `mkstages.py`, `stageslimit.py`, `stages.sh` | The three plates step by step, with the brightness limit | Figure 1, Table 1 |
| `getcut.py` | The same patches of sky on other plates | Figure 5a |
| `readclock.py`, `runclock3.py` | Every matched asteroid read as its own clock | Figure 5c |
| `nullw2.py` | Shuffled star motions for the last 32 plates | Figure 4 |
| `platecurves.py` | The time shift each single plate prefers | Figure 8b |
| `shiftlimit.py` | The same test without overexposed stars | Section 8 |
| `survey_data.py` | Collects `survey.json` from `results/dss/` | Figure 9 |
| `checknums.py` | Compares the numbers in the paper's text with the results | all sections |
