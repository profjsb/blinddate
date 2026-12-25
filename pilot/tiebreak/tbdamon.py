"""Direct test of the filter step: date Damon yellow/red plates from RR Lyrae stars alone in a 6-yr window, with the plate treated as blue and with its own filter."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,sys,os,glob,collections,numpy as np
S=bdpaths.arg(); import varclock2 as vc
from concurrent.futures import ProcessPoolExecutor
R=S+'/damon'; LAM={'dny':556.,'dsy':556.,'dnr':626.,'dsr':626.}
def setup():
    os.makedirs(R+'/show',exist_ok=True)
    for a,b in(('gv',S+'/gv'),('show/lc',S+'/rnd/show/lc')):
        if not os.path.islink(f'{R}/{a}'): os.symlink(b,f'{R}/{a}')
    C=collections.defaultdict(list); D={}; V=[dict(v,plates=[]) for v in json.load(open(S+'/rnd/show/vars.json')) if v['type'] in('RRAB','RRC')]
    for v in V:
        for x in csv.DictReader(json.load(open(f"{R}/show/lc/{v['name'].replace(' ','_').replace('/','_')}.json"))):
            if x['series'] in LAM and x['date_jd'] and x['magcal_magdep'] and float(x['time_accuracy_days'] or 1)<=.02: p=x['series']+x['plate_number'].zfill(5); C[p].append(v['name']); D[p]=(float(x['date_jd']),x['limiting_mag_local'] or '14')
    P=[p for p in C if len(C[p])>=5]; rg=np.random.default_rng(5); P=sorted(P); P=[P[i] for i in rg.permutation(len(P))[:48]]
    for v in V: v['plates']=[p for p in P if v['name'] in C[p]]
    from astropy.time import Time
    json.dump(V,open(R+'/show/vars.json','w')); json.dump({p:(0,0,Time(D[p][0],format='jd').isot+'Z','60',D[p][1]) for p in P},open(R+'/show/plates.json','w')); return {p:D[p][0] for p in P}
def go(a):
    p,t=a; rg=np.random.default_rng(int(p[3:])); c=t+rg.uniform(-2.5,2.5)*365.25; tg=np.arange(c-3*365.25,c+3*365.25,1/144.); o=[p]
    for lam in(430.,LAM[p[:3]]):
        V=vc.clock(R,p,tg,lam=lam,verbose=False); L=np.sum([l-l.max() for l,_ in V.values()],axis=0) if V else np.zeros(len(tg)); j=int(np.argmin(abs(tg-t))); near=abs(tg-t)<.02; o+=[len(V),float(L[near].max()),float(np.mean(L>L[near].max()))]
    return o
if __name__=='__main__':
    P=setup(); print('plates',len(P))
    with ProcessPoolExecutor(8) as ex: O=list(ex.map(go,P.items()))
    for k in('y','r'):
        q=np.array([x[1:] for x in O if x[0][2]==k and x[1]>=3],float); print({'y':'yellow','r':'red'}[k],'plates',len(q),'stars per plate %.1f'%q[:,0].mean(),'| lnL per star at the logged time: as blue %.2f, own filter %.2f'%(q[:,1].sum()/q[:,0].sum(),q[:,4].sum()/q[:,3].sum()),'| share of other times that fit better: as blue median %.4f, own filter %.4f'%(np.median(q[:,2]),np.median(q[:,5])),'| improved on %d of %d'%((q[:,5]<q[:,2]).sum(),len(q)))
