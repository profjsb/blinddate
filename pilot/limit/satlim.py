"""How far above the local plate limit can a star be before its DASCH magnitude goes wrong? Uses the eclipsing binaries of the fields already scored (no dates, no scores).
Level of each star = median on blue plates where it is 3-6 mag above the limit. Residual = measured - level, against depth = local limit - level. usage: satlim.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,glob,sys,collections,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA+'/'; NB=('dny','dsy','dnr','dsr'); SC=json.load(open(S+'fresh/scales.json'))
V={}
for R in('rnd','tb','.'):
    for v in json.load(open(f'{S}{R}/show/ebvars.json')): V[v['name']]=v
def one(v):
    o=[]; f=lambda x:float(x) if x not in('',None) else np.nan
    for x in csv.DictReader(json.load(open(f"{S}eb/lc/{v['name'].replace(' ','_').replace('/','_')}.json"))):
        if x['series'] in NB or x['series'] not in SC: continue
        m,l,e=f(x['magcal_magdep']),f(x['limiting_mag_local']),f(x['magcal_local_rms'])
        if np.isfinite(m) and np.isfinite(l) and m>0: o.append((m,l,e,SC[x['series']]['asec_mm'],int(x['aflags'] or 0),x['series']))
    m=np.array([q[0] for q in o]); l=np.array([q[1] for q in o]); lev=v['max']+v['amp']*.25
    for _ in range(4):
        i=(l-lev>3)&(l-lev<6)&(abs(m-lev)<2)
        if i.sum()<30: return []
        lev=float(np.median(m[i]))
    return [(v['name'],v['type'],lev,q[1]-lev,q[0]-lev,q[3],q[4],q[5],q[2]) for q in o]
if __name__=='__main__':
    with ProcessPoolExecutor(8) as ex: A=[x for r in ex.map(one,V.values(),chunksize=8) for x in r]
    d=np.array([a[3] for a in A]); r=np.array([a[4] for a in A]); sc=np.array([a[5] for a in A]); nm=np.array([a[0] for a in A]); lev=np.array([a[2] for a in A]); e=np.array([a[8] for a in A]); np.savez(S+'eb/satlim.npz',d=d,r=r,sc=sc,nm=nm,lev=lev,e=e,ser=np.array([a[7] for a in A]),fl=np.array([a[6] for a in A]))
    print('stars',len(set(nm)),'measurements',len(A)); B=[(0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,6.5),(6.5,7),(7,7.5),(7.5,8),(8,8.5),(8.5,9),(9,10),(10,12)]
    for t,s in(('all',sc<1e9),('scale<=110',sc<=110),('110-205',(sc>110)&(sc<=205)),('205-450',(sc>205)&(sc<=450)),('>450',sc>450)):
        print(t)
        for a,b in B:
            k=s&(d>=a)&(d<b)
            if k.sum()>30:
                u=[np.median(r[k&(nm==n)]) for n in set(nm[k].tolist())] if k.sum()<60000 else [np.nan]
                print('  depth %4.1f-%4.1f n %6d stars %3d median %+.2f  16-84%% %+.2f %+.2f  >+0.5: %.2f  < -0.5: %.2f  median over stars %+.2f'%(a,b,k.sum(),len(set(nm[k].tolist())),np.median(r[k]),*np.percentile(r[k],[16,84]),(r[k]>.5).mean(),(r[k]<-.5).mean(),np.median(u)))
