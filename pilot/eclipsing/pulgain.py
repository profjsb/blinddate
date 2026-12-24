"""Same gain at the logged time for the pulsating stars already scored. usage: pulgain.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,collections,numpy as np
from astropy.time import Time
S=bdpaths.DATA+'/'; R=S+sys.argv[1]; W=json.load(open(R+'/show/win.json')); PL=json.load(open(R+'/show/plates.json')); g=collections.defaultdict(list)
for p in W:
    z=np.load(f'{R}/show/tbv_{p}.npz'); I=json.loads(str(z['info'])); tf=float(z['tf0'])+np.arange(z['LV'].shape[1])*10/1440.; t=Time(PL[p][2].rstrip('Z')).jd
    if p in('mf10584','mf10523') or not tf[0]<=t<=tf[-1]: continue
    for l,i in zip(z['LV'],I): g[i[1]].append(float(np.interp(t,tf,l)-np.log(np.exp(l.astype(float)).mean())))
for k,v in g.items(): v=np.array(v); print(k,len(v),'gain mean %+.3f +- %.3f total %+.1f | below -1.5: %d above +1: %d'%(v.mean(),v.std()/len(v)**.5,v.sum(),(v<-1.5).sum(),(v>1).sum()))
