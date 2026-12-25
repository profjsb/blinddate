import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,numpy as np
from scipy.stats import spearmanr
S=bdpaths.DATA+'/'; Z=[z for z in json.load(open(S+'trail/drift.json')) if 'T3' in z]; A={z['plate']+z['name']:z for z in json.load(open(S+'trail/angles.json')) if 'best' in z}; X={z['plate']+z['name']:z['exp'] for z in json.load(open(S+'trail/score.json'))['asteroids'] if 'exp' in z}
pl={}
for z in Z: pl.setdefault(z['plate'],[]).append(z)
for q in pl.values():      # the sign of d is arbitrary in each fit: align it within the plate
    r0=max(q,key=lambda z:z['drift'])
    for z in q:
        if z['dx']*r0['dx']+z['dy']*r0['dy']<0:
            z['chi']=[z['chi'][i] for i in (0,2,1)]; z['T3']=[z['T3'][i] for i in (0,2,1)]
            for c in ('dx','dy','d_par','d_perp'): z[c]*=-1
    k=int(np.argmin(np.sum([z['chi'] for z in q],0)))
    for z in q: z['k']=k
w=lambda a:(a+90)%180-90
for p,q in pl.items():
    for z in q: a=A.get(p+z['name']); print('%-8s %-18s %3.0f"/h | star stretch %4.1f" par %+5.1f perp %+5.1f resid %.2f | chi2 0/+/-: %4.0f %4.0f %4.0f | T %4.0f %4.0f %4.0f -> model %s %4.0f, log %3.0f | direction miss %s'%(p,z['name'][:18],z['speed'],z['drift'],z['d_par'],z['d_perp'],z['star_resid'],*z['chi'],*z['T3'],'0+-'[z['k']],z['T3'][z['k']],X[p+z['name']],'%+.0f'%w(a['best']-a['pred']) if a else ''))
print('plates choosing: smeared star %d, drift %d'%(sum(q[0]['k']==0 for q in pl.values()),sum(q[0]['k']>0 for q in pl.values())))
def rep(n,Q,f):
    d={}
    for z in Q: d.setdefault(z['plate'],[]).append(z)
    t=np.array([np.median([f(z) for z in q]) for q in d.values()]); x=np.array([X[q[0]['plate']+q[0]['name']] for q in d.values()]); r=t/x; print('  %-34s plates %d ratio median %.2f 16-84%% %.2f-%.2f | median |err| %.0f min | within 25%%: %d | spearman %.2f p %.3f'%(n,len(t),np.median(r),*np.percentile(r,[16,84]),np.median(abs(t-x)),(abs(r-1)<.25).sum(),*spearmanr(t,x)))
for lab,Q in(('>=25"/h',[z for z in Z if z['speed']>=25]),('all speeds',Z)):
    print(lab); rep('smeared star (as before)',Q,lambda z:z['T3'][0]); rep('model chosen per plate',Q,lambda z:z['T3'][z['k']])

print('plates with two or more asteroids: spread of the times (max-min, min), before / after')
for p,q in pl.items():
    if len(q)>1: print('  ',p,'log %.0f'%X[p+q[0]['name']],'before',[round(z['T3'][0]) for z in q],'after',[round(z['T3'][z['k']]) for z in q],'chi2 per model',[round(sum(z['chi'][i] for z in q)) for i in range(3)],'speeds',[round(z['speed']) for z in q])
