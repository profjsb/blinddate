#!/bin/bash
# the three example plates with eclipsing binaries added.
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")/.." && pwd); cd "$BLINDDATE_DATA" || exit 1
P="${PYTHON:-python3} -W ignore"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
$P "$HERE"/eclipsing/stageseb.py . i30090 14.0 > eb/s_i.log 2>&1 &
$P "$HERE"/eclipsing/stageseb.py . mc35264 15.5 > eb/s_m.log 2>&1 &
$P "$HERE"/eclipsing/stageseb.py . rh05820 13.7 > eb/s_r.log 2>&1 &
wait
