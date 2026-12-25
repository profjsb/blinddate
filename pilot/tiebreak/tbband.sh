#!/bin/bash
# synthetic UBVRI (Gaia DR3 GSPC, VizieR I/360) for stars with V < limit within 1.3 deg of each field centre -> fresh/FIELD/bar/gspc.tsv ; usage: tbband.sh rnd|tb|nw [limit]
: "${BLINDDATE_DATA:?set it to the data folder}"; cd "$BLINDDATE_DATA" || exit 1
R=$1
for d in $R/fresh/*_*/; do f=$(basename $d); [ -s $d/bar/gspc.tsv ] && continue
 ( curl -s -L -m 100 -G https://vizier.cfa.harvard.edu/viz-bin/asu-tsv --data-urlencode "-source=I/360/syntphot" --data-urlencode "-out=Source,RA_ICRS,DE_ICRS,Umag,Bmag,Vmag,Rmag,Imag" --data-urlencode "-c=${f/_/ }" --data-urlencode "-c.r=1.3" --data-urlencode "-c.u=deg" --data-urlencode "Vmag=<${2:-15.5}" --data-urlencode "-out.max=200000" -o $d/bar/gspc.tsv ) &
 while [ $(jobs -r | wc -l) -ge 4 ]; do sleep .3; done
done; wait; wc -l $R/fresh/*_*/bar/gspc.tsv
