"""Finish freshgaia.py: same queries and COUNT(*) check, but only for strips that are missing or do not match their count; then join the strips. usage: gaiaretry.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import subprocess,sys,os,json,time
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord
R=bdpaths.root(sys.argv[1]); F=sorted({q['field'] for q in json.load(open(R+'/fresh/sample.json'))}); H='source_id,ra,dec,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,bp_rp'
def rd(o): return open(o).read().strip().split('\n') if os.path.exists(o) else []
def good(o): r,c=rd(o),rd(o+'.n'); return len(c)==2 and c[1].isdigit() and r and r[0]==H and len(r)-1==int(c[1])
def tap(q,to): return subprocess.run(['curl','-s','-m',str(to),'https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','MAXREC=500000','--data-urlencode','QUERY='+q],capture_output=True,text=True).stdout
def go(a):
    n,k=a; ra,de=map(float,n.split('_')); b=SkyCoord(ra,de,unit='deg').galactic.b.deg; cut=[0,14,15,15.5,16] if abs(b)<10 else [0,14.5,15.5,16.5,17.5]; o=f'{R}/fresh/{n}/bar/part_4_{k}.csv'
    if good(o): return n,k,'had'
    W=f"FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},1.55)) AND g.phot_g_mean_mag>={cut[k]} AND g.phot_g_mean_mag<{cut[k+1]}"
    for i in range(40):
        c=tap('SELECT COUNT(*) AS n '+W,45); r=tap('SELECT '+','.join('g.'+x for x in H.split(','))+' '+W,58); open(o+'.n','w').write(c); open(o,'w').write(r)
        if good(o): print(n,k,'fetched after',i+1,'tries',flush=True); return n,k,'ok'
        time.sleep(min(20,3+2*i))
    return n,k,'BAD'
with ThreadPoolExecutor(3) as ex: Z=list(ex.map(go,[(n,k) for n in F for k in range(4)]))
bad=[z for z in Z if z[2]=='BAD']; print('bad',bad)
for n in F:
    if not any(z[0]==n for z in bad):
        L=[]
        for k in range(4): t=rd(f'{R}/fresh/{n}/bar/part_4_{k}.csv'); L+=t if k==0 else t[1:]
        open(f'{R}/fresh/{n}/bar/g4.csv','w').write('\n'.join(L)+'\n'); print(n,'ok',len(L)-1)
print('done')
