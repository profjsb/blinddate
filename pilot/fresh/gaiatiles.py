"""Gaia DR4 for one dense field as 36 small cones that cover the 36 star tiles (same columns and G<16 limit), each verified against COUNT(*). usage: gaiatiles.py R field"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,time,json,subprocess,os
from concurrent.futures import ThreadPoolExecutor
R,n=bdpaths.root(sys.argv[1]),sys.argv[2]; B=f'{R}/fresh/{n}/bar'; T=json.load(open(B+'/tiles.json')); H='source_id,ra,dec,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,bp_rp'
def tap(q,to):
    r=subprocess.run(['curl','-s','-m',str(to),'https://gea.esac.esa.int/tap-server/tap/sync','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','MAXREC=500000','--data-urlencode','QUERY='+q],capture_output=True,text=True); return r.stdout.strip().split('\n')
def go(i):
    o=f'{B}/cone_{i}.json'
    if os.path.exists(o): return i,json.load(open(o))
    W=f"FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{T[i][0]:.6f},{T[i][1]:.6f},0.275)) AND g.phot_g_mean_mag<16"
    for k in range(60):
        c=tap('SELECT COUNT(*) AS n '+W,50); r=tap('SELECT '+','.join('g.'+x for x in H.split(','))+' '+W,50)
        if len(c)==2 and c[1].isdigit() and len(r)-1==int(c[1]) and r[0]==H: json.dump(r[1:],open(o,'w')); print(i,c[1],flush=True); return i,r[1:]
        time.sleep(min(30,8+2*k))
    print('BAD',i,c[-1:],len(r),flush=True); return i,None
with ThreadPoolExecutor(2) as ex: O=list(ex.map(go,range(36)))
if all(r is not None for _,r in O):
    L=list(dict.fromkeys(x for _,r in O for x in r)); print('stars',len(L))
    for k in range(4): q=L[k::4]; open(f'{B}/part_4_{k}.csv','w').write('\n'.join([H]+q)+'\n'); open(f'{B}/part_4_{k}.csv.n','w').write(f'n\n{len(q)}\n')
print('done',sum(r is not None for _,r in O))
