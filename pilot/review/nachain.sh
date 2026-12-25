#!/bin/bash
# PROTOCOL-review.md, part C, after napick.py: fetch, then date the 30 plates in the order of the method. Needs BLINDDATE_DATA and PYTHON. Resumable.
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); P="${PYTHON:-python3} -W ignore"; L=$BLINDDATE_DATA/na; export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
say(){ echo "[$(date +%H:%M:%S)] $*"; }
for w in stars catalogs; do $P "$HERE"/review/nafetch.py $w > $L/fetch_$w.log 2>&1; tail -1 $L/fetch_$w.log | rg -q done || { say "$w incomplete"; tail -3 $L/fetch_$w.log; exit 1; }; say "$(tail -1 $L/fetch_$w.log)"; done
(cd "$HERE" && shasum -a 256 passband.py wcsfit.py epoch_joint.py tiebreak/tbfilter.py tiebreak/tbwin.py fresh/rndprop.py fresh/rndmatch.py fresh/astprop.py limit/ltcomb.py limit/ltpuls.py limit/lteb.py review/rvcomb.py review/nascore.py ../paper/PROTOCOL-review.md) > $L/frozen.sha; say "checksums locked"
$P "$HERE"/tiebreak/tbfilter.py na > $L/filter.log 2>&1; $P "$HERE"/tiebreak/tbwin.py na > $L/win.log 2>&1; say "$(tail -1 $L/win.log)"
for m in scan horizons refine; do $P "$HERE"/fresh/rndprop.py na $m > $L/$m.log 2>&1 || { say "$m FAILED"; tail -5 $L/$m.log; exit 1; }; say "$m: $(tail -1 $L/$m.log | cut -c1-200)"; done
$P "$HERE"/review/nafetch.py sky > $L/fetch_sky.log 2>&1; say "$(tail -2 $L/fetch_sky.log | tr '\n' ' ')"
$P "$HERE"/review/nascore.py run
