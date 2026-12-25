import bdpaths
import json,csv,sys,numpy as np
from scipy.optimize import minimize
S=bdpaths.root(sys.argv[1] if len(sys.argv)>1 else 'web')
for name,P0 in (('SUDra',0.66042001),('RRGem',0.39731060)):
    r=[x for x in csv.DictReader(json.load(open(f'{S}/lc_{name}.json'))) if x['magcal_magdep'] and x['time_accuracy_days']]
    t=np.array([float(x['date_jd']) for x in r]); m=np.array([float(x['magcal_magdep']) for x in r]); ta=np.array([float(x['time_accuracy_days']) for x in r])
    e=np.array([float(x['magcal_local_rms'] or .3) for x in r]); ok=(ta<.02)&(abs(m-np.median(m))<1.5)&(e<.35); T0=2430000.
    K=5
    def X(ph): return np.column_stack([np.ones(len(ph))]+[f(2*np.pi*k*ph) for k in range(1,K+1) for f in(np.cos,np.sin)])
    def phase(t,dP,b): n=(t-T0)/P0; return n-dP*n+b*n*n
    def cost(q,full=False):
        ph=phase(t[ok],q[0]*1e-6,q[1]*1e-11); A=X(ph); w=np.ones(len(ph))
        for _ in range(4): c=np.linalg.lstsq(A*w[:,None],m[ok]*w,rcond=None)[0]; z=(m[ok]-A@c)/.15; w=1/np.sqrt(1+z*z/2)
        return (c,m[ok]-A@c) if full else np.log1p(z*z/2).sum()
    g=[(cost((a,b)),a,b) for a in np.arange(-24,24.1,1.) for b in np.arange(-12,12.1,1.5)]; g.sort()
    q=min((minimize(cost,x[1:],method='Nelder-Mead',options=dict(xatol=.01,fatol=.01,maxiter=150)) for x in g[:3]),key=lambda o:o.fun).x
    q0=min((minimize(lambda a:cost((a[0],0)),[x[1]],method='Nelder-Mead') for x in sorted(g)[:3]),key=lambda o:o.fun)
    c,res=cost(q,True); sig=1.4826*np.median(abs(res-np.median(res)))
    G=np.linspace(0,1,1000,endpoint=False); L=X(G)@c
    # per-detection 68% credible width in time, given one magnitude and one star
    w=[]; 
    for ph,mm in list(zip(phase(t[ok],q[0]*1e-6,q[1]*1e-11)%1,m[ok]))[::7]:
        pr=np.exp(-.5*((mm-L)/sig)**2)+1e-3; pr/=pr.sum(); w.append((np.sort(pr)[::-1].cumsum()<.68).sum()/1000*P0*24)
    # shift test: use all plates in a 3-yr block to recover a common clock offset
    tt=t[ok]; off=[]
    for y in np.arange(tt.min(),tt.max(),1000):
        s=(tt>=y)&(tt<y+1000)
        if s.sum()<25: continue
        ph=phase(tt[s],q[0]*1e-6,q[1]*1e-11); d=np.linspace(-.3,.3,241); C=[np.log1p(((m[ok][s]-X(ph+x)@c)/sig)**2/2).sum() for x in d]; off.append((d[int(np.argmin(C))])*P0*1440)
    n=(t[ok]-T0)/P0; drift=np.ptp(q[1]*1e-11*n*n)*P0*24
    print(f'{name}: N={ok.sum()} amp={np.ptp(L):.2f} mag, scatter={sig:.3f} mag; dP/P={-q[0]*1e-6:.2e}; quadratic term moves phase by {drift:.2f} h across the plates; cost linear {q0.fun:.0f} vs quadratic {cost(q):.0f}')
    print(f'   one star, one plate: 68% region median {np.median(w):.1f} h (best 10%: {np.percentile(w,10):.1f} h) of a {P0*24:.1f} h cycle;  clock offsets by ~2.7-yr block: rms {np.std(off):.0f} min, n={len(off)}')
    bad=(ta>.5)&(abs(m-np.median(m))<1.5); rr=m[bad]-X(phase(t[bad],q[0]*1e-6,q[1]*1e-11))@c; print('   1-day-accuracy points:',bad.sum(),'scatter',round(float(1.4826*np.median(abs(rr))),2),'vs constant-star expectation',round(float(1.4826*np.median(abs(m[bad]-np.median(m[bad])))),2))
