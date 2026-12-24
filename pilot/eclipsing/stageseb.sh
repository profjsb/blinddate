#!/bin/bash
# the three example plates with eclipsing binaries added. usage: stageseb.sh S
cd $1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
env/bin/python -W ignore code/stageseb.py $1 i30090 14.0 > eb/s_i.log 2>&1 &
env/bin/python -W ignore code/stageseb.py $1 mc35264 15.5 > eb/s_m.log 2>&1 &
env/bin/python -W ignore code/stageseb.py $1 rh05820 13.7 > eb/s_r.log 2>&1 &
wait
