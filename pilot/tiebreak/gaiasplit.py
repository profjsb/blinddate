"""One faint strip in narrow magnitude slices (same cone, columns and limits as freshgaia.py); each slice is checked against COUNT(*).
usage: gaiasplit.py R field k lo hi nslices"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,time,subprocess
from concurrent.futures import ThreadPoolExecutor
R,n,k=bdpaths.root(sys.argv[1]),*sys.argv[2:4]; lo,hi=map(float,sys.argv[4:6]); m=int(sys.argv[6]); ra,de=map(float,n.split('_')); H='source_id,ra,dec,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,bp_rp'; o=f'{R}/fresh/{n}/bar/part_4_{k}.csv'
def tap(q,to): return subprocess.run(['curl','-s','-m',str(to),'https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','MAXREC=500000','--data-urlencode','QUERY='+q],capture_output=True,text=True).stdout.strip().split('\n')
W=lambda a,b:f"FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},1.55)) AND g.phot_g_mean_mag>={a} AND g.phot_g_mean_mag<{b}"
E=[round(lo+(hi-lo)*i/m,4) for i in range(m+1)]
def go(i):
    f=f'{o}.s{m}_{i}'
    if os.path.exists(f): return open(f).read().split('\n')
    for t in range(12):
        c=tap('SELECT COUNT(*) AS n '+W(E[i],E[i+1]),50); r=tap('SELECT '+','.join('g.'+x for x in H.split(','))+' '+W(E[i],E[i+1]),58)
        if len(c)==2 and c[1].isdigit() and r[0]==H and len(r)-1==int(c[1]): open(f,'w').write('\n'.join(r[1:])); print(i,E[i],c[1],'try',t+1,flush=True); return r[1:]
        time.sleep(2+t)
    print(i,'BAD',c[-1][:60],len(r),flush=True)
with ThreadPoolExecutor(4) as ex: Z=list(ex.map(go,range(m)))
if all(z is not None for z in Z):
    L=[x for z in Z for x in z if x]; assert len({x.split(',')[0] for x in L})==len(L)
    open(o,'w').write('\n'.join([H]+L)+'\n'); open(o+'.n','w').write(f'n\n{len(L)}\n'); print('strip complete',len(L))
