"""What clock shift do RR Lyrae stars prefer for MF plates before, inside and after the suspect run (mf10134-mf11001)? Templates exclude all MF plates of 1925-1928. Also keeps every plate with its star count. usage: mfshift2.py out.json ROOT..."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,re,numpy as np
S=bdpaths.DATA; import varclock2 as vc, phasetrack as pt
from concurrent.futures import ProcessPoolExecutor
GR=[('mf before',lambda s,n,y:s=='mf' and 1924.5<y and n<10104),('mf suspect',lambda s,n,y:s=='mf' and 10104<=n<=11002 and n!=10848),('mf after',lambda s,n,y:s=='mf' and n>11002 and y<1929.5),('ax/a 1926',lambda s,n,y:s in('ax','a') and 1926.29<y<1927)]
H=np.arange(-12,12,.1); keep0=pt.data
def one(a):
    R,v=a; r=[x for x in csv.DictReader(json.load(open(f"{R}/show/lc/{v['name'].replace(' ','_').replace('/','_')}.json"))) if x['date_jd'] and x['magcal_magdep']]; o=[]
    P=[]
    for x in r:
        y=2000+(float(x['date_jd'])-2451545)/365.25; n=int(x['plate_number'])
        for g,(_,f) in enumerate(GR):
            if f(x['series'],n,y) and float(x['time_accuracy_days'] or 1)<=.02 and float(x['magcal_local_rms'] or 1)<.4: P.append((g,x['series']+x['plate_number'],float(x['date_jd']),float(x['magcal_magdep'])))
    if not P: return o
    bad={round(p[2],5) for p in P}
    def data(S_,v_,drop=None): t,m=keep0(S_,v_,drop); k=np.array([round(q,5) not in bad for q in t]); return t[k],m[k]
    pt.data=data; T=pt.track(R,v,use_gaia=False); pt.data=keep0
    if T is None or np.ptp(T.G)<2.5*T.sd: return o
    for g,p,t,m in P:
        ph,er=T.phase(t+H/24)
        if er.max()>.06: continue
        l=np.log(.93*np.exp(-.5*((m-np.interp(ph,np.arange(201)/200,np.r_[T.G,T.G[0]]))/T.sd)**2)/T.sd/2.507+.07/6); o.append((g,p,v['name'],t,l-l.max()))
    return o
if __name__=='__main__':
    J={}
    for R in map(bdpaths.root,sys.argv[2:]):
        for v in json.load(open(R+'/show/vars.json')):
            if v['type'] in('RRAB','RRC','HADS'): J[v['name']]=(R,v)
    with ProcessPoolExecutor(4) as ex: O=[x for o in ex.map(one,J.values(),chunksize=3) for x in o]
    out={}
    for g,(n,_) in enumerate(GR):
        q=[x for x in O if x[0]==g]
        if not q: print(n,'none'); continue
        L=np.sum([x[4] for x in q],0); j=int(np.argmax(L)); z=int(np.argmin(abs(H))); s=int(np.argmin(abs(H-6.51))); w=np.exp(L-L[j]); w/=w.sum(); m=(w*H).sum(); print('%-11s %3d plates %4d measurements %3d stars | best shift %+.2f h +- %.2f | lnL per measurement at 0 h %.2f, at +6.51 h %.2f | lnL(+6.51)-lnL(0) = %+.1f'%(n,len({x[1] for x in q}),len(q),len({x[2] for x in q}),m,np.sqrt((w*(H-m)**2).sum()),L[z]/len(q),L[s]/len(q),L[s]-L[z]))
        pl={}
        for x in q: pl.setdefault(x[1],[]).append(x[4])
        NS={p:len({x[2] for x in q if x[1]==p}) for p in pl}; ALL={p:[float(np.sum(l,0)[s]-np.sum(l,0)[z]),NS[p],float(H[int(np.argmax(np.sum(l,0)))])] for p,l in pl.items()}; pl={p:np.sum(l,0) for p,l in pl.items() if len(l)>=3}; d=np.array([l[s]-l[z] for l in pl.values()]); print('     plates with 3+ stars %d: prefer +6.51 h %d, prefer 0 h %d (by more than 2 in lnL: %d, %d)'%(len(d),(d>0).sum(),(d<0).sum(),(d>2).sum(),(d<-2).sum())); out[n]=dict(H=H.tolist(),L=L.tolist(),n=len(q),all=ALL,plates={p:float(l[s]-l[z]) for p,l in pl.items()})
        if g==1: print('     ',sorted((int(p[2:]),round(float(l[s]-l[z]),1)) for p,l in pl.items()))
    json.dump(out,open(bdpaths.root(sys.argv[1]),'w'))
