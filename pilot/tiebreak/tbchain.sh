#!/bin/bash
# everything after the draw, in the protocol's order; the data must be there (data/download.py m44 tb)
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); cd "$BLINDDATE_DATA" || exit 1
R=tb; P="${PYTHON:-python3} -W ignore"; export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
say(){ echo "[$(date +%H:%M:%S)] $*"; }
python3 "$HERE"/../data/download.py --check m44 tb > /dev/null || { echo "data incomplete: run data/download.py m44 tb"; exit 1; }
$P "$HERE"/tiebreak/tbfilter.py $R > $R/filter.log 2>&1; say filter done; $P "$HERE"/tiebreak/tbwin.py $R > $R/win.log 2>&1; tail -1 $R/win.log
for m in scan horizons refine; do $P "$HERE"/fresh/rndprop.py $R $m > $R/$m.log 2>&1; say "$m: $(tail -1 $R/$m.log)"; done
$P "$HERE"/tiebreak/tbrun.py $R 7 > $R/tb.log 2>&1; say "locked test: $(tail -1 $R/tb.log)"; $P "$HERE"/tiebreak/ptrun.py $R 7 > $R/pt.log 2>&1; say "tracking: $(tail -1 $R/pt.log)"
