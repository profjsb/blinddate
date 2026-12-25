#!/bin/bash
# PROTOCOL-moon.md, after "mo.py pick": everything up to, but not including, the scoring. The plate download runs beside the rest. Needs BLINDDATE_DATA and PYTHON. Resumable.
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); P="${PYTHON:-python3} -W ignore"; L=$BLINDDATE_DATA/mo; export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
say(){ echo "[$(date +%H:%M:%S)] $*"; }
(cd "$HERE" && shasum -a 256 passband.py wcsfit.py epoch_joint.py tiebreak/tbfilter.py tiebreak/tbwin.py fresh/rndprop.py fresh/rndmatch.py fresh/astprop.py limit/ltcomb.py limit/ltpuls.py limit/lteb.py review/rvcomb.py moon/moonlib.py moon/mooncomb.py moon/moonscore.json moon/mo.py moon/moscore.py ../paper/PROTOCOL-moon.md) > $L/frozen.sha; say "checksums locked"
$P "$HERE"/moon/mo.py stars > $L/fetch_stars.log 2>&1 & W=$!       # the first call also makes the folders and the plate list
until [ -s $L/show/plates.json ]; do kill -0 $W 2>/dev/null || { say "setup FAILED"; tail -5 $L/fetch_stars.log; exit 1; }; sleep 1; done; sleep 1
$P "$HERE"/moon/mo.py sky > $L/fetch_sky.log 2>&1 & SKY=$!
$P "$HERE"/moon/mo.py catalogs > $L/fetch_catalogs.log 2>&1 & wait $W $!
for w in stars catalogs; do tail -1 $L/fetch_$w.log | rg -q done || { say "$w incomplete"; tail -3 $L/fetch_$w.log; exit 1; }; say "$(tail -1 $L/fetch_$w.log)"; done
while kill -0 $SKY 2>/dev/null && [ "$(rg --files -uu -g '*.json' $L/fresh/*/bar/tiles | wc -l)" -lt 1080 ]; do sleep 5; done; say "star tiles in"       # the filter and the star motions need them
$P "$HERE"/tiebreak/tbfilter.py mo > $L/filter.log 2>&1; $P "$HERE"/tiebreak/tbwin.py mo > $L/win.log 2>&1; say "$(tail -1 $L/win.log)"
for m in scan horizons refine; do $P "$HERE"/fresh/rndprop.py mo $m > $L/$m.log 2>&1 || { say "$m FAILED"; tail -5 $L/$m.log; exit 1; }; say "$m: $(tail -1 $L/$m.log | cut -c1-200)"; done
wait $SKY; $P "$HERE"/moon/mo.py sky > $L/fetch_sky2.log 2>&1; say "$(tail -2 $L/fetch_sky.log | tr '\n' ' ') top-up: $(tail -2 $L/fetch_sky2.log | tr '\n' ' ')"
