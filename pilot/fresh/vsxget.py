import subprocess,sys
from concurrent.futures import ThreadPoolExecutor
S=sys.argv[1]
J={'M':'M','DCEP':'DCEP*','CEP':'CEP*','CW':'CW*','RRAB':'RRAB*','RRC':'RRC*','RR':'RR','HADS':'HADS*','SXPHE':'SXPHE*','DSCT':'DSCT*','EA':'EA*'}
def go(k):
    o=f'{S}/dens/v_{k}.tsv'
    a=['curl','-s','-L','-m','55','-G','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv']
    for q in ('-source=B/vsx/vsx','Type='+J[k],'max=<17.5','-out=OID,Name,Type,max,min,l_min,f_min,Period,RAJ2000,DEJ2000','-out.max=400000'): a+=['--data-urlencode',q]
    subprocess.run(a+['-o',o]); return k,sum(1 for l in open(o,errors='ignore') if l[:1].isdigit())
with ThreadPoolExecutor(4) as ex: print(list(ex.map(go,J)))
