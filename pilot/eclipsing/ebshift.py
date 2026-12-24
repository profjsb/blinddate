"""The 1926 MF clock error seen by eclipsing binaries alone. Same groups, same shift grid and same likelihood as mfshift2.py. Templates (ebclock.py, 5000 d either side of 1926.6) leave out every MF plate of 1925-1928 and every plate being tested. usage: ebshift.py out.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,numpy as np
S=bdpaths.DATA; import ebclock as eb, varclock2 as vc
from concurrent.futures import ProcessPoolExecutor
GR=[('mf before',lambda s,n,y:s=='mf' and 1924.5<y and n<10104),('mf suspect',lambda s,n,y:s=='mf' and 10104<=n<=11002 and n!=10848),('mf after',lambda s,n,y:s=='mf' and n>11002 and y<1929.5),('ax/a 1926',lambda s,n,y:s in('ax','a') and 1926.29<y<1927)]
HEL='-helio' in sys.argv; H=np.arange(-12,12.001,.05); T0=2424733.; RES=[]
def helio(t,ra,de):
    '''days to add to a geocentric time to refer it to the Sun'''
    n=t-2451545.; g=np.radians(357.528+.9856003*n); l=np.radians(280.46+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g); e=np.radians(23.439); R=1.00014-.01671*np.cos(g); a,d=np.radians(ra),np.radians(de)
    return -.0057755*R*(np.cos(l)*np.cos(a)*np.cos(d)+np.sin(l)*(np.sin(e)*np.sin(d)+np.cos(e)*np.cos(d)*np.sin(a)))
def one(v):
    try: r=eb.curve(v['name'])
    except Exception: return []
    r=[x for x in r if x['magcal_magdep'] and x['series'] not in vc.NONBLUE]
    t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')); se=np.array([x['series'] for x in r]); no=np.array([int(x['plate_number']) for x in r]); y=2000+(t-2451545)/365.25
    if not len(t): return []
    if HEL: t=t+helio(t,v['ra'],v['dec'])
    ok=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5); gr=np.full(len(t),-1)
    for g,(_,f) in enumerate(GR): gr[[bool(f(a,b,c)) for a,b,c in zip(se,no,y)]]=g
    k=ok&(gr<0)&~((se=='mf')&(y>1925)&(y<1929))&(abs(t-T0)<5000); P=np.where(ok&(gr>=0))[0]
    if k.sum()<(150 if v['type']=='EA' else 40) or not len(P): return []
    z=eb.template(v,t[k],m[k],T0)
    if z is None: return []
    f,G,sd,nin=z
    if np.ptp(G)<2.5*sd: return []
    o=[]
    for i in P:
        l=np.log(.93*np.exp(-.5*((m[i]-G[(((t[i]+H/24-T0)*f)%1*400).astype(int)%400])/sd)**2)/sd/2.507+.07/6); o.append((int(gr[i]),se[i]+str(no[i]),v['name'],v['type'],(l-l.max()).tolist()))
    return o
if __name__=='__main__':
    J={}
    for R in('rnd','tb','.'):
        for v in json.load(open(f'{S}/{R}/show/ebvars.json')): J[v['name']]=v
    with ProcessPoolExecutor(6) as ex: O=[x for o in ex.map(one,J.values(),chunksize=8) for x in o]
    out={}; s=int(np.argmin(abs(H-6.51))); z=int(np.argmin(abs(H))); print('stars tried',len(J))
    for g,(n,_) in enumerate(GR):
        q=[x for x in O if x[0]==g]
        if not q: print(n,'none'); continue
        L=np.sum([x[4] for x in q],0); w=np.exp(L-L.max()); w/=w.sum(); mu=(w*H).sum(); print('%-11s %3d plates %4d measurements %3d stars | best %+.2f +- %.2f h (peak %+.1f) | lnL(+6.51)-lnL(0) = %+.1f'%(n,len({x[1] for x in q}),len(q),len({x[2] for x in q}),mu,np.sqrt((w*(H-mu)**2).sum()),H[int(np.argmax(L))],L[s]-L[z]),{k:round(float(sum(x[4][s]-x[4][z] for x in q if x[3]==k)),1) for k in('EA','EB','EW')})
        pl={}
        for x in q: pl.setdefault(x[1],[]).append(x[4])
        d={p:(float(np.sum(l,0)[s]-np.sum(l,0)[z]),len(l)) for p,l in pl.items()}; e=[a for a,b in d.values() if b>=3]; print('     plates with 3+ stars %d: prefer +6.51 h by >2: %d, prefer 0 h by >2: %d, undecided %d'%(len(e),sum(a>2 for a in e),sum(a<-2 for a in e),sum(abs(a)<=2 for a in e)))
        out[n]=dict(H=H.tolist(),L=L.tolist(),n=len(q),nstar=len({x[2] for x in q}),plates=d)
    json.dump(out,open(bdpaths.root(sys.argv[1]),'w'))
