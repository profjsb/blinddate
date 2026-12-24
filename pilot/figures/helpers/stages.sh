#!/bin/bash
: "${BLINDDATE_DATA:?set it to the data folder}"; HERE=$(cd "$(dirname "$0")" && pwd); mkdir -p "$BLINDDATE_DATA/figwork/stage" && cd "$BLINDDATE_DATA/figwork" || exit 1
P="${PYTHON:-python3} -B -W ignore"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
$P "$HERE"/stageslimit.py . i30090 14.0 > stage/i30090.log 2>&1 &
$P "$HERE"/stageslimit.py . mc35264 15.5 > stage/mc35264.log 2>&1 &
$P "$HERE"/stageslimit.py . rh05820 13.7 > stage/rh05820.log 2>&1 &
wait
