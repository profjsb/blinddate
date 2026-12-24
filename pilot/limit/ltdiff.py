"""What the 6 mag limit changed on the 60 plates already scored: stars dropped, what they said about the logged time, and how each plate's answer moved."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,collections,numpy as np
from astropy.time import Time
S=bdpaths.DATA+'/'; D=collections.defaultdict(list); K=collections.defaultdict(list); CH=collections.defaultdict(list)
def rd(f):
    z=np.load(f); return z['LV'],json.loads(str(z['info'])),float(z['tf0'])
def ans(R,k,p):
    G=lambda c='':json.load(open(f'{R}/show/{k}_{p}{c}.json')); b=G()['both']; top=max(x[0] for c in('mirror','flip','rot') for x in G('_'+c)['null']); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; return ('RIGHT' if abs(b.get('minus_log',99))<=.5 else 'WRONG') if ok else '-',round(b['margin'],1),b['nmatch'],round(b.get('minus_log',99),2),round(b['peak']-top,1)
for r in('rnd','tb'):
    R=S+r; W=json.load(open(R+'/show/win.json')); PL=json.load(open(R+'/show/plates.json'))
    for p in W:
        t=Time(PL[p][2].rstrip('Z')).jd+(6.51/24 if p in('mf10584','mf10523') else 0); nd=[]
        for a,b in(('tbv','ltp'),('ebv','lte')):
            L,I,t0=rd(f'{R}/show/{a}_{p}.npz'); L2,I2,_=rd(f'{R}/show/{b}_{p}.npz'); tf=t0+np.arange(L.shape[1])/144.; N={i[0]:l for l,i in zip(L2,I2)}
            if not tf[0]<=t<=tf[-1]: continue
            g=lambda l:float(np.interp(t,tf,l)-np.log(np.exp(l.astype(float)).mean()))
            for l,i in zip(L,I):
                if i[0] in N: K[i[1]].append((g(l),g(N[i[0]]))); CH[p].append(g(N[i[0]])-g(l))
                else: D[i[1]].append((round(g(l),2),p,i[0])); nd.append((i[0],i[1],round(g(l),1)))
        x,y=ans(R,'eb',p),ans(R,'lt',p)
        if x[0]!=y[0] or abs(x[1]-y[1])>3: print(r,p,'before',x,'after',y,'dropped',nd,'kept stars changed by %.1f in total'%sum(CH[p]))
print('\ndropped stars: type, n, mean gain at the true time, below -1.5, above +1'); al=[]
for k,v in D.items(): q=np.array([x[0] for x in v]); al+=list(q); print(k,len(q),'%.2f +- %.2f'%(q.mean(),q.std()/len(q)**.5),(q<-1.5).sum(),(q>1).sum())
al=np.array(al); print('all',len(al),'%.2f +- %.2f'%(al.mean(),al.std()/len(al)**.5))
print('kept stars: gain before, after'); 
for k,v in K.items(): q=np.array(v); print(k,len(q),'%.3f %.3f'%tuple(q.mean(0)))
