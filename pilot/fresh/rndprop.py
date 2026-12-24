"""One pass over all plates: which asteroids cross which plate during its blind window, brighter than Vlim+0.5. Then one Horizons call per asteroid
(heliocentric states every 10 yr, 1880-1990), and local integration (about 5 yr at most) to 2-day states per plate.
usage: rndprop.py R scan|horizons|refine"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,os,subprocess,time,numpy as np
R=bdpaths.root(sys.argv[1]); import astprop as A
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
from astropy.time import Time; from astropy.coordinates import get_body_barycentric
W=json.load(open(R+'/show/win.json'))      # plate -> dict(ra,dec,rad,vl,jd0,jd1)
def helio_earth(t):
    TT=Time(t,format='jd',scale='tdb'); return (get_body_barycentric('earth',TT,ephemeris='builtin').xyz-get_body_barycentric('sun',TT,ephemeris='builtin').xyz).to('au').value.T
def scan(a):
    E,idx=a; r,v=A.state(E); ep=E[0,0]; lo=min(w['jd0'] for w in W.values()); h=2.; t,P=A.planets(ep,lo-3,-h); tw=t[::2]; r=np.ascontiguousarray(r).copy(); v=np.ascontiguousarray(v).copy()
    w=W.values(); ra=np.radians([q['ra'] for q in w]); de=np.radians([q['dec'] for q in w]); C=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; cR=np.cos(np.radians([q['rad'] for q in w])); J0=np.array([q['jd0'] for q in w])-h; J1=np.array([q['jd1'] for q in w])+h; VL=np.array([q['vl'] for q in w])+.6
    first=int(np.argmax(tw<=J1.max())); Eh=helio_earth(tw[first:]); A.steps(r,v,P[:2*first+1],A.GM,A.K2,-h); out=set()
    for k in range(first,(len(t)-1)//2):
        on=np.where((tw[k]>=J0)&(tw[k]<=J1))[0]
        if len(on):
            e=Eh[k-first]; u,D=A.astrometric(r,v,e); near=u@C[on].T>cR[on]; q=np.where(near.any(1))[0]
            if len(q):
                V=A.vmag(E[q,7],E[q,8],np.sqrt((r[q]**2).sum(1)),D[q],np.sqrt(e@e)); m=near[q]&(V[:,None]<VL[on]); aa,bb=np.where(m); out|=set(zip(idx[q[aa]].tolist(),on[bb].tolist()))
        A.steps(r,v,P[2*k:2*k+3],A.GM,A.K2,-h)
    return out
EP=[round(2451545+(y-2000)*365.25)+.5 for y in range(1880,2000,10)]
def vec(n):
    o=f'{R}/show/vec/{n}.txt'
    for k in range(6):
        if os.path.exists(o) and '$$EOE' in open(o).read(): break
        a=['curl','-s','-m','40','-o',o,'-G','https://ssd.jpl.nasa.gov/api/horizons.api']
        for q in ('format=text',"COMMAND='%s;'"%n,"OBJ_DATA='NO'","EPHEM_TYPE='VECTORS'","CENTER='500@10'","REF_PLANE='FRAME'","OUT_UNITS='AU-D'","VEC_TABLE='2'","CSV_FORMAT='YES'","TLIST='%s'"%' '.join('%.1f'%e for e in EP)): a+=['--data-urlencode',q]
        subprocess.run(a); time.sleep(.2+k)
    try:
        L=[l.split(',') for l in open(o).read().split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]; x=np.array([[float(v) for v in l[2:8]] for l in L]); assert len(x)==len(EP) and all(abs(float(l[0])-e)<.01 for l,e in zip(L,EP)); return n,x
    except Exception: return n,None
def refine(a):
    p,w,names,X,HG=a; T0=w['jd0']-4; T1=w['jd1']+4; h=1.; o={}
    for e,ep in enumerate(EP):
        for sg in(1,-1):
            end=((ep+EP[e+1])/2 if e+1<len(EP) else ep+2200) if sg==1 else ((ep+EP[e-1])/2 if e else ep-2200)
            if (sg==1 and (ep>T1 or end<T0)) or (sg==-1 and (ep<T0 or end>T1)): continue
            n=int(abs(end-ep)/h); t,PL=A.planets(ep,ep+sg*n*h,sg*h); r,v=np.ascontiguousarray(X[:,e,:3]).copy(),np.ascontiguousarray(X[:,e,3:]).copy()
            for k in range(n+1):
                tt=t[2*k]
                if k%2==0 and T0-2<=tt<=T1+2: o[tt]=(r.copy(),v.copy())
                if 2*k+2>=len(t) or (sg==1 and tt>T1+2) or (sg==-1 and tt<T0-2): break
                A.steps(r,v,PL[2*k:2*k+3],A.GM,A.K2,sg*h)
    T=np.array(sorted(o)); T=T[np.r_[True,np.diff(T)>.5]]; np.savez(f'{R}/show/ref_{p}.npz',T=T,R=np.array([o[t][0] for t in T]),V=np.array([o[t][1] for t in T]),H=HG[:,0],G=HG[:,1],names=np.array(names)); return p,len(names),len(T),float(np.diff(T).max())
if __name__=='__main__':
    m=sys.argv[2]; E0,N=A.elements(R,15.5); t0=time.time()
    if m=='scan':
        q=np.maximum(E0[:,2]*(1-E0[:,1]),1.05); q=5*np.log10(q*(q-1)+1e-3); bright=np.where(E0[:,7]+q<max(w['vl'] for w in W.values())+.8)[0]; jobs=[]
        for e in np.unique(E0[bright,0]):
            b=bright[E0[bright,0]==e]
            for c in np.array_split(b,max(1,min(6,len(b)//300+1))): jobs.append((E0[c],c))
        print('asteroids able to reach the limit',len(bright),'jobs',len(jobs),flush=True)
        with ProcessPoolExecutor(6) as ex: O=set().union(*ex.map(scan,jobs))
        json.dump(sorted(O),open(R+'/show/pairs.json','w')); print('pairs',len(O),'distinct asteroids',len({i for i,_ in O}),round(time.time()-t0),'s')
    if m=='horizons':
        P=json.load(open(R+'/show/pairs.json')); os.makedirs(R+'/show/vec',exist_ok=True); L=sorted({N[i].split()[0] for i,_ in P}); g=0
        with ThreadPoolExecutor(4) as ex:
            for k,(n,x) in enumerate(ex.map(vec,L)):
                g+=x is not None
                if k%300==299: print(k+1,len(L),g,round(time.time()-t0),flush=True)
        print('done',len(L),g,round(time.time()-t0))
    if m=='refine':
        P=json.load(open(R+'/show/pairs.json')); VEC={n:vec(n)[1] for n in sorted({N[i].split()[0] for i,_ in P})}; print('missing',[n for n in VEC if VEC[n] is None]); J=[]
        for b,p in enumerate(W):
            ids=[i for i,c in P if c==b and VEC[N[i].split()[0]] is not None]; J.append((p,W[p],[N[i] for i in ids],np.array([VEC[N[i].split()[0]] for i in ids]),np.array([[E0[i,7],E0[i,8]] for i in ids])))
        with ProcessPoolExecutor(6) as ex:
            for r in ex.map(refine,J): print(*r,round(time.time()-t0),flush=True)
