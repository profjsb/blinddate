#!/bin/bash
# after the main DSS fetch: retry what failed, take the first 3,000 positions with an image, then both frozen stages. usage: dsschain.sh S
cd $1; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; P="env/bin/python -W ignore"
until rg -q '^done' dss/main.log && rg -q '^done' dss/maingaia2.log; do sleep 3; done
$P code/dssgaia2.py dss/main 20270102 3150 6 > dss/retry_gaia.log 2>&1; $P code/dssget.py dss/main 20270102 3150 8 > dss/retry.log 2>&1; tail -1 dss/retry.log
shasum -a 256 -c dss/frozen.sha dss/frozen_time.sha 2>&1 | rg -v ': OK$'
$P code/dsssample.py dss/main 3000 || exit 1
$P code/dssfit.py dss/main dss/main.json -top 7 $(cat dss/main/sample.txt)
$P code/dssfit.py dss/main dss/main_sh.json -top 7 -shuffle $(cat dss/main/sample.txt)
$P code/dssshow.py dss/main.json -list > dss/main_show.txt; $P code/dssshow.py dss/main_sh.json > dss/main_sh_show.txt; $P code/dssplates.py dss/main.json > dss/main_plates.txt
$P code/dssast.py dss/main dss/main.json dss/main_ast.npz -log; $P code/dssoff36.py dss/main dss/main.json dss/main_ast.npz dss/main_off.json > /dev/null; $P code/dssday.py dss/main_off.json > dss/main_day.txt
echo "ALL DONE"
