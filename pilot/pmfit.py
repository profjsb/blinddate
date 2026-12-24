"""Blind proper-motion epoch per plate. Uses only measured positions + Gaia DR4; logged date used only for comparison."""
import bdpaths
import json,csv,sys,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
os.chdir(bdpaths.root(sys.argv[1] if len(sys.argv)>1 else 'web')); REF=2017.5
g=[r for r in csv.DictReader(open('gaia4.csv')) if r['pmra']]
G=np.array([[float(r[k]) for k in('ra','dec','pmra','pmdec','phot_g_mean_mag')]+[float(r['bp_rp'] or .9)] for r in g])
tiles=json.load(open('tiles.json')); plates=[l.split() for l in open('plates.txt')]
def load(p,i):
    f=f't_{p}_{i}.json'
    if not os.path.exists(f): return None
    try: r=json.load(open(f))
    except Exception: return None
    if not isinstance(r,list) or len(r)<8: return None
    r=list(csv.DictReader(r)); return np.array([[float(x['ra_deg']),float(x['dec_deg'])] for x in r if x['ra_deg']])
def cost_tile(D,ra0,de0,T,scale,shuffle=None):
    c=np.cos(np.radians(de0)); d=np.c_[(D[:,0]-ra0)*c,D[:,1]-de0]*3600
    m=(abs((G[:,0]-ra0)*c)<.2)&(abs(G[:,1]-de0)<.2); s=G[m]; pm=s[:,2:4]/1000
    if shuffle is not None: pm=pm[np.random.default_rng(shuffle).permutation(len(pm))]
    s0=np.c_[(s[:,0]-ra0)*c,s[:,1]-de0]*3600; out=[]; nm=0; resid=None
    for t in T:
        cat=s0+pm*(t-REF); A=np.zeros((5,2)); Q=np.c_[(s[:,4]-13)/2,s[:,5]-.9]; 
        for rad in (12,6,4,4):
            pred=cat+np.c_[np.ones(len(cat)),cat/600,Q]@A
            dist=np.hypot(pred[:,None,0]-d[None,:,0],pred[:,None,1]-d[None,:,1]); j=dist.argmin(1); k=dist.argmin(0)
            ok=(dist[np.arange(len(j)),j]<rad)&(k[j]==np.arange(len(j)))
            if ok.sum()<12: break
            X=np.c_[np.ones(ok.sum()),cat[ok]/600,Q[ok]]; Y=d[j[ok]]-cat[ok]; w=np.ones(len(X))
            for _ in range(5):
                A=np.linalg.lstsq(X*w[:,None],Y*w[:,None],rcond=None)[0]; r2=((Y-X@A)**2).sum(1)/scale**2; w=np.sqrt(1/(1+r2/2))
        if ok.sum()<12: out.append(np.nan); continue
        r2=((Y-X@A)**2).sum(1)/scale**2; cap=(rad/scale)**2
        # robust loss; catalogued stars left unmatched pay the cap so that losing a fast star costs something
        out.append((2*np.log1p(r2/2)).sum()+(len(cat)-ok.sum())*2*np.log1p(cap/2)); nm=ok.sum(); resid=np.median(np.sqrt(((Y-X@A)**2).sum(1)))/1.177
    return np.array(out),nm,resid
def fit(p,shuffle=None):
    T=np.arange(1850,2031,3.); L=[(D,*tiles[i][:2]) for i in range(len(tiles)) for D in [load(p,i)] if D is not None]
    L=[l for l in L if np.isfinite(cost_tile(*l,[1860.,1905.,1950.,1990.],.8,shuffle)[0]).all()]
    if len(L)<2: return p,None
    # noise scale from the data itself, evaluated at the best epoch, two passes
    sc=.8
    for _ in range(2):
        R=[cost_tile(D,a,b,T,sc,shuffle) for D,a,b in L]; C=np.sum([np.where(np.isfinite(r[0]),r[0],np.nanmax(r[0])) for r in R],0); t0=T[np.nanargmin(C)]
        rs=[cost_tile(D,a,b,[t0],sc,shuffle)[2] for D,a,b in L]; sc=float(np.median([x for x in rs if x]))
    Tf=np.arange(t0-8,t0+8.01,.5); P=np.array([cost_tile(D,a,b,Tf,sc,shuffle)[0] for D,a,b in L]); P=np.where(np.isfinite(P),P,np.nanmax(P,1,keepdims=True)); C=P.sum(0)
    def mn(C):
        k=int(np.nanargmin(C)); lo=max(0,k-6); hi=min(len(C),k+7); q=np.polyfit(Tf[lo:hi]-Tf[k],C[lo:hi],2); return (Tf[k]-q[1]/2/q[0],1/np.sqrt(q[0])) if q[0]>0 else (Tf[k],np.nan)
    t,s=mn(C); jk=[mn(C-x)[0] for x in P]; n=len(jk); sj=np.sqrt((n-1)/n*np.sum((np.array(jk)-np.mean(jk))**2))
    return p,(t,s,sj,sc,sum(r[1] for r in R),n)
def job(a): return fit(*a)
if __name__=='__main__':
    ps=[p[0] for p in plates if any(os.path.exists(f't_{p[0]}_{i}.json') for i in range(6))]
    with ProcessPoolExecutor(6) as ex: real=list(ex.map(job,[(p,None) for p in ps])); null=list(ex.map(job,[(p,1) for p in ps]))
    yr={p[0]:2000+(float(p[1])-2451545)/365.25 for p in plates}; out=[]
    print('plate     logged   blind   fit-log  formal jackknife  sigma"  nstar tiles | PM-shuffled null')
    for (p,r),(_,n) in zip(real,null):
        if r is None: print(p,'too few stars'); continue
        print(f'{p:9s} {yr[p]:7.2f} {r[0]:7.1f} {r[0]-yr[p]:+7.1f} {r[1]:6.1f} {r[2]:6.1f}    {r[3]:5.2f} {r[4]:5d} {r[5]} | '+(f'{n[0]:.0f}' if n else '-')); out.append((p,yr[p],*r))
    d=np.array([o[2]-o[1] for o in out]); print('median diff %.2f yr, median |diff| %.2f, within 5 yr: %d/%d'%(np.median(d),np.median(abs(d)),(abs(d)<5).sum(),len(d)))
    json.dump([[float(v) if i else v for i,v in enumerate(o)] for o in out],open('pmfitm.json','w'))
