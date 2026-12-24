#!/bin/bash
# the locked chain from the asteroid scan on; all data are already on disk. usage: tbrest.sh S
S=$1
R=$S/tb
cd $S
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
P="$S/env/bin/python -W ignore"
for m in scan horizons refine; do
  $P code/rndprop.py $R $m > $R/$m.log 2>&1 || { echo "$m FAILED"; tail -5 $R/$m.log; exit 1; }
  date +%H:%M:%S; tail -1 $R/$m.log | cut -c1-200
done
$P code/tbrun.py $R 7 > $R/tb.log 2>&1; date +%H:%M:%S; echo "locked test"; tail -2 $R/tb.log | cut -c1-200
$P code/ptrun.py $R 7 > $R/pt.log 2>&1; date +%H:%M:%S; echo "tracking"; tail -2 $R/pt.log | cut -c1-200
