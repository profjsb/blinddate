#!/bin/bash
# the new matcher must reproduce the three published M44 answers: 18.3/8.6, 27.0/19.0, 50.7/42.4 without comb at site 0
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); cd "$BLINDDATE_DATA" || exit 1
P="${PYTHON:-python3} -W ignore"; export OMP_NUM_THREADS=1
one() { $P "$HERE"/fresh/rndmatch.py . $1 $2 -nocomb -site 0 -o rnd/reg.$1.a.json; $P "$HERE"/fresh/rndmatch.py . $1 $2 -o rnd/reg.$1.b.json; $P "$HERE"/fresh/rndmatch.py . $1 $2 -ctl flip -nocomb -site 0 -o rnd/reg.$1.c.json; }
one i30090 14.0 > rnd/reg_i.log 2>&1 &
one rh05820 13.7 > rnd/reg_r.log 2>&1 &
one mc35264 15.5 > rnd/reg_m.log 2>&1 &
wait
cat rnd/reg_i.log rnd/reg_r.log rnd/reg_m.log
