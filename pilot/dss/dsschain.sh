#!/bin/bash
# after data/download.py dss: fetch and measure the images that are not kept (more than 15 deg from the ecliptic), take the first 3,000 positions with an image, then both frozen stages.
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); cd "$BLINDDATE_DATA" || exit 1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; P="${PYTHON:-python3} -W ignore"
$P "$HERE"/dss/dssgaia2.py dss/main 20270102 3150 6 > dss/retry_gaia.log 2>&1; $P "$HERE"/dss/dssget.py dss/main 20270102 3150 8 > dss/main.log 2>&1; tail -1 dss/main.log
# the frozen checksums (pilot/results/dss/*.sha) are those of the scripts as they were run, before they took their paths from BLINDDATE_DATA: git commit b91b0a4
$P "$HERE"/dss/dsssample.py dss/main 3000 || exit 1
$P "$HERE"/dss/dssfit.py dss/main dss/main.json -top 7 $(cat dss/main/sample.txt)
$P "$HERE"/dss/dssfit.py dss/main dss/main_sh.json -top 7 -shuffle $(cat dss/main/sample.txt)
$P "$HERE"/dss/dssshow.py dss/main.json -list > dss/main_show.txt; $P "$HERE"/dss/dssshow.py dss/main_sh.json > dss/main_sh_show.txt; $P "$HERE"/dss/dssplates.py dss/main.json > dss/main_plates.txt
$P "$HERE"/dss/dssast.py dss/main dss/main.json dss/main_ast.npz -log; $P "$HERE"/dss/dssoff36.py dss/main dss/main.json dss/main_ast.npz dss/main_off.json > /dev/null; $P "$HERE"/dss/dssday.py dss/main_off.json > dss/main_day.txt
echo "ALL DONE"
