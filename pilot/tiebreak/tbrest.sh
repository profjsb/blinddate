#!/bin/bash
# the locked chain from the asteroid scan on; all data are already on disk.
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); cd "$BLINDDATE_DATA" || exit 1
R=tb
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
P="${PYTHON:-python3} -W ignore"
for m in scan horizons refine; do
  $P "$HERE"/fresh/rndprop.py $R $m > $R/$m.log 2>&1 || { echo "$m FAILED"; tail -5 $R/$m.log; exit 1; }
  date +%H:%M:%S; tail -1 $R/$m.log | cut -c1-200
done
$P "$HERE"/tiebreak/tbrun.py $R 7 > $R/tb.log 2>&1; date +%H:%M:%S; echo "locked test"; tail -2 $R/tb.log | cut -c1-200
$P "$HERE"/tiebreak/ptrun.py $R 7 > $R/pt.log 2>&1; date +%H:%M:%S; echo "tracking"; tail -2 $R/pt.log | cut -c1-200
