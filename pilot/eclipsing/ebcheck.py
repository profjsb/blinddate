"""What each eclipsing binary says about the logged time. gain = lnL(logged) - ln(mean L over the window). For the design plates (R=rnd) while tuning.
usage: ebcheck.py R [plate...]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,time,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA; R=S+'/'+sys.argv[1]
def one(p):
    import ebclock
    from astropy.time import Time
    t0=time.time(); z=np.load(f'{R}/show/tbv_{p}.npz'); tf=float(z['tf0'])+np.arange(z['LV'].shape[1])*10/1440.; tru=Time(json.load(open(R+'/show/plates.json'))[p][2].rstrip('Z')).jd
    B=json.load(open(R+'/show/band.json')).get(p,{}); lam=B.get('syn',430.) if B.get('syn_err',99)<30 else 430.; o=ebclock.clock(R,p,tf,lam); r=[]
    for n,(l,ty) in o.items():
        a=float(np.log(np.exp(l).mean())); r.append((n,ty,float(np.interp(tru,tf,l)-a),a-float(l.min()),*ebclock.INFO[n][1:]))
    return p,r,time.time()-t0,bool(tf[0]<=tru<=tf[-1])
if __name__=='__main__':
    P=sys.argv[2:] or [p for p in json.load(open(R+'/show/win.json'))]
    with ProcessPoolExecutor(7) as ex: O=list(ex.map(one,P))
    A=[(p,*x) for p,r,_,ok in O if ok for x in r]; json.dump(A,open(f'{S}/eb/check_{sys.argv[1]}.json','w'))
    print('plates',len(O),'slowest %.0f s'%max(o[2] for o in O),'log outside window',[o[0] for o in O if not o[3]])
    for t in('EA','EB','EW'):
        q=[a for a in A if a[2]==t]
        if not q: continue
        g=np.array([a[3] for a in q]); print('%s: %d used on %d plates | gain at the logged time mean %+.3f +- %.3f, total %+.1f | below -1.5: %d, above +1: %d'%(t,len(q),len({a[0] for a in q}),g.mean(),g.std()/len(g)**.5,g.sum(),(g<-1.5).sum(),(g>1).sum()))
        if t=='EA':
            i=np.array([a[10]-a[11]>2.5*a[7] for a in q]); print('   EA faint enough to be in eclipse on the plate: %d, gains'%i.sum(),np.round(g[i],1).tolist())
