#!/bin/bash
W=/private/tmp/claude-501/s/614807069942/scratchpad; S=/private/tmp/claude-501/s/657388081850/scratchpad; cd $W
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
$S/env/bin/python -B -W ignore stageslimit.py $S i30090 14.0 > stage/i30090.log 2>&1 &
$S/env/bin/python -B -W ignore stageslimit.py $S mc35264 15.5 > stage/mc35264.log 2>&1 &
$S/env/bin/python -B -W ignore stageslimit.py $S rh05820 13.7 > stage/rh05820.log 2>&1 &
wait
