"""Gaia DR4 astrometry for each fresh field, in declination strips; each strip's row count is checked with a COUNT query."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import subprocess,sys,os,json,time
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord
S=bdpaths.root(sys.argv[1]); F=sys.argv[2:] or sorted({q['field'] for q in json.load(open(S+'/fresh/sample.json'))})
def tap(q,o,to):
    if os.path.exists(o): os.remove(o)
    subprocess.run(['curl','-s','-m',str(to),'-o',o,'https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','MAXREC=500000','--data-urlencode','QUERY='+q])
    return open(o).read().strip().split('\n') if os.path.exists(o) else []
def strip(a):
    n,k,K=a; ra,de=map(float,n.split('_')); b=SkyCoord(ra,de,unit='deg').galactic.b.deg; g=16 if abs(b)<10 else 17.5
    cut=[0,14.5,15.5,16.5,17.5] if g>16 else [0,14,15,15.5,16]; o=f'{S}/fresh/{n}/bar/part_{K}_{k}.csv'
    W=f"FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},1.55)) AND g.phot_g_mean_mag>={cut[k]} AND g.phot_g_mean_mag<{cut[k+1]}"
    for _ in range(6):
        c=tap('SELECT COUNT(*) AS n '+W,o+'.n',45); r=tap('SELECT g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.parallax,g.ruwe,g.phot_g_mean_mag,g.bp_rp '+W,o,55)
        if len(c)==2 and c[1].isdigit() and len(r)-1==int(c[1]): return n,k,int(c[1])
        time.sleep(2)
    return n,k,f'BAD count={c[-1:]} rows={len(r)-1}'
J=[(n,k,4) for n in F for k in range(4)]
with ThreadPoolExecutor(3) as ex: R=list(ex.map(strip,J))
for n in F:
    q=[r for r in R if r[0]==n]
    if all(isinstance(r[2],int) for r in q):
        L=[]
        for k in range(4): t=open(f'{S}/fresh/{n}/bar/part_4_{k}.csv').read().strip().split('\n'); L+=t if k==0 else t[1:]
        open(f'{S}/fresh/{n}/bar/g4.csv','w').write('\n'.join(L)+'\n'); print(n,'ok',len(L)-1,flush=True)
    else: print(n,q,flush=True)
print('done')
