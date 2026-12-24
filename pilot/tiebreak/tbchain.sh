#!/bin/bash
# everything after the draw, in the protocol's order; each stage waits for its data. usage: tbchain.sh S
S=$1; R=$S/tb; P="$S/env/bin/python -W ignore"; cd $S; export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
say(){ echo "[$(date +%H:%M:%S)] $*"; }
$P code/gaiaretry.py $R > $R/gaia.log 2>&1
until rg -q '^done' $R/gaia.log && [ $(ls $R/fresh/*/bar/tiles/*.json 2>/dev/null | wc -l) -ge 1080 ]; do sleep 5; pgrep -qf "rndfetch.py $R" || rg -q '^done' $R/fetch.log || { say "fetch died"; exit 1; }; done
say "star tiles and Gaia ready"; cat $R/gaia.log; if [ $(rg -c ' ok ' $R/gaia.log) -lt 10 ]; then say "Gaia incomplete"; exit 2; fi
$P code/tbfilter.py $R > $R/filter.log 2>&1; say filter done; $P code/tbwin.py $R > $R/win.log 2>&1; tail -1 $R/win.log
for m in scan horizons refine; do $P code/rndprop.py $R $m > $R/$m.log 2>&1; say "$m: $(tail -1 $R/$m.log)"; done
until rg -q '^done' $R/fetch.log && rg -q '^done' $R/vars.log; do sleep 10; done; say "$(tail -1 $R/fetch.log) | $(tail -1 $R/vars.log)"
$P code/tbrun.py $R 7 > $R/tb.log 2>&1; say "locked test: $(tail -1 $R/tb.log)"; $P code/ptrun.py $R 7 > $R/pt.log 2>&1; say "tracking: $(tail -1 $R/pt.log)"
