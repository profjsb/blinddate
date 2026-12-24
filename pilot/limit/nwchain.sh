#!/bin/bash
# after the draw, in the protocol's order. Each stage waits only for the data it needs. usage: nwchain.sh S
S=$1
R=$S/nw
P="$S/env/bin/python -W ignore"
cd $S
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
say(){ echo "[$(date +%H:%M:%S)] $*"; }
until rg -q '^done' $R/gaia.log && rg -q '^done' $R/band.log && [ $(ls $R/fresh/*/bar/tiles/ | rg -c 'json$') -ge 1080 ]; do sleep 5; done
say "star tiles, Gaia and synthetic magnitudes ready"
$P code/tbfilter.py $R > $R/filter.log 2>&1 &
$P code/tbwin.py $R > $R/win.log 2>&1 &
wait
tail -1 $R/win.log
for m in scan horizons refine; do
  $P code/rndprop.py $R $m > $R/$m.log 2>&1 || { say "$m FAILED"; tail -5 $R/$m.log; exit 1; }
  say "$m: $(tail -1 $R/$m.log | cut -c1-200)"
done
until rg -q '^done' $R/fetch.log && rg -q '^done' $R/vars.log && rg -q '^nw with curves' $R/ebvars.log; do sleep 5; done
say "all data ready: $(tail -1 $R/fetch.log) | $(tail -1 $R/vars.log) | $(tail -1 $R/ebvars.log)"
