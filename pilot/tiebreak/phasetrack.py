"""Long phase tracking of RR Lyrae and high-amplitude delta Scuti stars: one star, all its DASCH plates (1885-1992), plus Gaia's time of maximum (about 2014).
 1. light-curve shape and frequency from the densest era (blue plates only);
 2. step outward in blocks of time: predicted phase from a drifting-frequency (Kalman) model, then the phase shift that best fits the block; a block is accepted only if one shift is clearly best
    and it lies near the prediction, so the cycle count is never guessed;
 3. smooth forward and backward: phase and its error at any date, period changes included.
usage: import phasetrack; T=phasetrack.track(S,star,skip=(t0,t1) to hide data); ph,err=T.phase(times)"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,sys,numpy as np
import varclock2 as vc
Q=(1.0e-7)**2       # variance of the random walk in frequency (cycles/day)^2 per day; about 0.15 cycle of extra drift in 30 yr
GRID=np.linspace(0,1,200,endpoint=False)
def data(S,v,drop=None):
    r=[x for x in csv.DictReader(json.load(open(f"{S}/show/lc/{v['name'].replace(' ','_').replace('/','_')}.json"))) if x['date_jd'] and x['magcal_magdep'] and x['series'] not in vc.NONBLUE and not(drop and x['series']+x['plate_number'].zfill(5)==drop)]
    t,m,e,d=[vc.arr(r,k) for k in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')]; g=(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(d,nan=1)<=vc.CFG[v['type']][3])&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5); o=np.argsort(t[g]); return t[g][o],m[g][o]
class Track: pass
def track(S,v,drop=None,skip=None,around=None,use_gaia=True,block=25):
    """skip: (t0,t1) hides data; around: (t,w) hides data within w days of t (plate's own night)"""
    t,m=data(S,v,drop); k=np.ones(len(t),bool)
    if skip: k&=~((t>skip[0])&(t<skip[1]))
    if around: k&=abs(t-around[0])>around[1]
    t,m=t[k],m[k]
    if len(t)<60: return None
    K=vc.CFG[v['type']][0]; n=np.array([((t>c-2500)&(t<c+2500)).sum() for c in np.arange(t[0],t[-1]+1,500)]); c0=np.arange(t[0],t[-1]+1,500)[int(np.argmax(n))]; g=abs(t-c0)<2500
    if g.sum()<60: return None
    tc=c0; f0=1/v['P']; base=np.ptp(t[g]); fs=f0*(1+np.arange(-6e-5,6e-5,.12/base/f0)); f=fs[int(np.argmin([vc.rob(vc.design((t[g]-tc)*z,2),m[g])[1] for z in fs]))]; fs=f+np.linspace(-1,1,21)*.12/base; f=fs[int(np.argmin([vc.rob(vc.design((t[g]-tc)*z,K),m[g])[1] for z in fs]))]
    def shape(ph,mm): c,_=vc.rob(vc.design(ph,K),mm); G=vc.design(GRID,K)@c; sd=max(1.4826*np.median(abs(mm-vc.design(ph,K)@c)),.1); return c,G,sd
    c,G,sd=shape((t[g]-tc)*f,m[g])
    if np.ptp(G)<2*sd: return None
    sh=np.arange(-.5,.5,.01)
    def shift(tt,mm,prior,ps):
        """phase shift of one block about the predicted one"""
        ph=((tt-tc)*f)[:,None]+prior+sh[None]; M=np.interp(ph%1,np.r_[GRID,1],np.r_[G,G[0]]); L=np.log(.93*np.exp(-.5*((mm[:,None]-M)/sd)**2)/sd/2.507+.07/6).sum(0); P=L-.5*(sh/max(ps,.02))**2; j=int(np.argmax(P)); far=abs((sh-sh[j]+.5)%1-.5)>.15; w=np.exp(L-L[j]); w=w*(abs(sh-sh[j])<.15); s=np.sqrt((w*(sh-sh[j])**2).sum()/w.sum()); return sh[j],max(s,.008),float(L[j]-L[far].max()),float(L[j]-np.log(.07/6+.93*np.mean(np.exp(-.5*((mm[:,None]-G[None])/sd)**2),1)/sd/2.507).sum())
    # blocks of up to `block` plates or 1500 d
    B=[]; i=0
    while i<len(t):
        j=i+1
        while j<len(t) and j-i<block and t[j]-t[i]<1500: j+=1
        if j-i>=6: B.append((i,j))
        i=j
    bt=np.array([t[i:j].mean() for i,j in B]); s0=int(np.argmin(abs(bt-tc))); obs={}
    x=np.array([0.,0.]); P0=np.diag([.05**2,(.02/base)**2])
    def step(x,P,dt): F=np.array([[1,dt],[0,1]]); a=abs(dt); W=Q*np.array([[a**3/3,np.sign(dt)*a*a/2],[np.sign(dt)*a*a/2,a]]); return F@x,F@P@F.T+W
    H=np.array([1.,0.])
    for order in(range(s0,len(B)),range(s0-1,-1,-1)):
        x_,P_,tp=x.copy(),P0.copy(),bt[s0] if order.start==s0 else bt[s0]
        if order.start!=s0 and s0 in obs: x_=np.array([obs[s0][0],0.])
        for b in order:
            y,V=step(x_,P_,bt[b]-tp); ps=np.sqrt(V[0,0])
            if ps>.17: break                                        # cycle count no longer safe
            i,j=B[b]; d,s,lead,qual=shift(t[i:j],m[i:j],y[0],ps)
            if lead>3 and qual>2 and abs(d)<3.5*np.hypot(ps,s): obs[b]=(y[0]+d,s*1.5); R=(s*1.5)**2; Kk=V@H/(V[0,0]+R); x_,P_,tp=y+Kk*d,V-np.outer(Kk,H@V),bt[b]
    if len(obs)<3: return None
    T=Track(); T.f,T.tc,T.sd=f,tc,sd; z=sorted(obs); T.t=bt[z]; T.y=np.array([obs[b][0] for b in z]); T.s=np.array([obs[b][1] for b in z]); T.gaia=None; T.star=v['name']; T.nb=len(B)
    def smooth(tq):
        """phase shift and error at times tq from all accepted blocks (Kalman forward + backward, combined)"""
        tq=np.atleast_1d(tq); out=np.empty((len(tq),2)); fw=[];
        def run(ts,ys,ss):
            X=np.array([ys[0],0.]); V=np.diag([ss[0]**2,(2e-5)**2]); L=[(ts[0],X,V)]
            for a,b,c_ in zip(ts[1:],ys[1:],ss[1:]): X,V=step(X,V,a-L[-1][0]); Kk=V@H/(V[0,0]+c_**2); X,V=X+Kk*(b-X[0]),V-np.outer(Kk,H@V); L.append((a,X,V))
            return L
        A=run(T.t,T.y,T.s); Z=run(T.t[::-1],T.y[::-1],T.s[::-1])
        for i,q in enumerate(tq):
            r=[]; a=np.searchsorted(T.t,q)
            if a>0: r.append(step(A[a-1][1],A[a-1][2],q-A[a-1][0]))
            if a<len(T.t): b=len(T.t)-1-a; r.append(step(Z[b][1],Z[b][2],q-Z[b][0]))
            if len(r)==2: I=[np.linalg.inv(v_) for _,v_ in r]; C=np.linalg.inv(I[0]+I[1]); out[i]=(C@(I[0]@r[0][0]+I[1]@r[1][0]))[0],np.sqrt(C[0,0])
            else: out[i]=r[0][0][0],np.sqrt(r[0][1][0,0])
        return out
    T.smooth=smooth
    # Gaia time of maximum as an end point: accepted only if the tracked phase already agrees
    if use_gaia:
        g_=gaiamax(S,v)
        if g_:
            y,e=smooth(g_)[0]; pm=GRID[int(np.argmin(G))]; d=(pm-((g_-tc)*f+y)+.5)%1-.5; T.gaia=(float(d),float(e));
            if e<.12 and abs(d)<3*np.hypot(e,.04): T.t=np.r_[T.t,g_]; T.y=np.r_[T.y,y+d]; T.s=np.r_[T.s,.04]
    # shape again, from every plate with the tracked phases
    q=np.linspace(t[0],t[-1],300); yq=smooth(q); y_=np.interp(t,q,yq[:,0]); e_=np.interp(t,q,yq[:,1]); ok=e_<.06
    if ok.sum()>=60: c,G,T.sd=shape(((t-tc)*f+y_)[ok],m[ok])
    T.G=G; T.n=int(ok.sum())
    def phase(tt):
        tt=np.atleast_1d(tt); q=np.linspace(tt.min(),tt.max(),max(3,int(np.ptp(tt)/60)+2)); yq=smooth(q); return ((tt-tc)*f+np.interp(tt,q,yq[:,0]))%1,np.interp(tt,q,yq[:,1])
    T.phase=phase; return T
_E={}
def gaiamax(S,v):
    if S not in _E:
        import glob; f=lambda x:float(x) if x.strip() else np.nan; q=[]
        for o in glob.glob(S+'/gv/rr_*.tsv'):
            for l in open(o):
                x=l.rstrip('\n').split('\t')
                if len(x)==15 and x[0].strip().isdigit(): q.append([f(x[i]) for i in(1,2,8,7)])
        _E[S]=np.array(q)
    G=_E[S]; d=np.hypot((G[:,0]-v['ra'])*np.cos(np.radians(v['dec'])),G[:,1]-v['dec'])*3600; k=int(np.argmin(d)); e=G[k,2] if np.isfinite(G[k,2]) else G[k,3]; return float(e+2455197.5) if d[k]<5 and np.isfinite(e) else None
if __name__=='__main__':
    # hide all plates within w of 1912, 1938 or 1972 and predict the phase there; truth = the hidden plates themselves
    from concurrent.futures import ProcessPoolExecutor
    S=bdpaths.root(sys.argv[1]); V=[v for v in json.load(open(S+'/show/vars.json')) if v['type'] in('RRAB','RRC','HADS')]
    def one(v):
        o=[]; F=track(S,v,use_gaia=False)
        if F is None: return v['name'],None,[]
        for yr in(1912,1938,1972):
            c=2451545+(yr-2000)*365.25; x=F.smooth(c)[0]
            if x[1]>.05 or not(F.t[0]<c<F.t[-1]): continue
            for w in(1000,2500,5000):
                T=track(S,v,skip=(c-w,c+w),use_gaia=False)
                if T is None: o.append((yr,w,np.nan,np.nan,np.nan)); continue
                a=(c-F.tc)*F.f+x[0]+0*F.f; b=(c-T.tc)*T.f+T.smooth(c)[0][0]; off=GRID[int(np.argmin(T.G))]-GRID[int(np.argmin(F.G))]; # align shapes by cross-correlation
                cc=[np.sum((np.roll(T.G,k)-T.G.mean()-F.G+F.G.mean())**2) for k in range(200)]; k=int(np.argmin(cc)); d=((b+k/200.)-a+.5)%1-.5; o.append((yr,w,d,T.smooth(c)[0][1],1))
        return v['name'],dict(gaia=F.gaia,nb=F.nb,used=len(F.t),span=(F.t[0],F.t[-1])),o
    globals()['one']=one
    import multiprocessing as mp
    with ProcessPoolExecutor(8,mp_context=mp.get_context('fork')) as ex: O=list(ex.map(one,V,chunksize=4))
    ok=[x for x in O if x[1]]; print('stars',len(V),'tracked',len(ok),'| median span yr %.0f'%np.median([(x[1]['span'][1]-x[1]['span'][0])/365.25 for x in ok]),'blocks used %.0f%%'%(100*sum(x[1]['used'] for x in ok)/sum(x[1]['nb'] for x in ok)))
    for w in(1000,2500,5000):
        q=np.array([r for x in ok for r in x[2] if r[1]==w],float); g=np.isfinite(q[:,2]); e=q[g]; con=e[:,3]<.12; print('plates hidden within %.0f yr: predicted %d of %d; confident (<0.12) %d: median |phase error| %.3f, within 0.1: %.0f%%, rms z %.2f'%(w/365.25,g.sum(),len(q),con.sum(),np.median(abs(e[con,2])),100*np.mean(abs(e[con,2])<.1),np.sqrt(np.mean((e[con,2]/np.hypot(e[con,3],.02))**2))),'| all: median %.3f'%np.median(abs(e[:,2])))
