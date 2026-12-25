"""Eclipsing-binary clock (PROTOCOL-eclipsing.md): likelihood of each trial time from the brightness of EA, EB and EW stars on one plate.
EB, EW: harmonic template as varclock2. EA: flat level with two dips half a cycle apart (free depths, width, phase), fitted on phase bins.
usage: import ebclock; out = ebclock.clock(R, plate, tgrid, lam) gives {name: (lnL, type)}; ebclock.INFO holds fit details"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,re,numpy as np
import ltpuls as vc
S=bdpaths.DATA; NB=200; X=(np.arange(NB)+.5)/NB; WID=(.012,.018,.027,.04,.06,.09); INFO={}; _C={}
def curve(name):
    if name not in _C:
        o=name.replace(' ','_').replace('/','_'); _C[name]=[x for x in csv.DictReader(json.load(open(f'{S}/eb/lc/{o}.json'))) if x['date_jd']]
    return _C[name]
def dip(x,w):
    x=(x+.5)%1-.5; return np.exp(-.5*(np.abs(x)/w)**3)
DM={w:(np.array([dip(X-p,w) for p in X]),np.array([dip(X-p-.5,w) for p in X])) for w in WID}     # [phase of eclipse, bin]
def fitEA(ph,m):
    """best (loss, p, w, level, d1, d2) for one period"""
    b=np.minimum((ph*NB).astype(int),NB-1); n=np.bincount(b,minlength=NB).astype(float); y=np.bincount(b,m,minlength=NB); best=None; yy=(m*m).sum(); N=len(m); k=NB
    for w,(A,B) in DM.items():
        a1,b1=A@n,B@n; aa=(A*A)@n; bb=(B*B)@n; ab=(A*B)@n; ya,yb=A@y,B@y; M=np.empty((k,3,3))
        M[:,0,0]=N; M[:,0,1]=M[:,1,0]=a1; M[:,0,2]=M[:,2,0]=b1; M[:,1,1]=aa+.5; M[:,2,2]=bb+.5; M[:,1,2]=M[:,2,1]=ab
        v=np.stack([np.full(k,y.sum()),ya,yb],1); c=np.linalg.solve(M,v[:,:,None])[:,:,0]; ss=yy-(c*v).sum(1)
        ss=np.where((c[:,1]>0)&(c[:,2]>-.1)&(c[:,1]>=c[:,2]),ss,np.inf); j=int(np.argmin(ss))
        if best is None or ss[j]<best[0]: best=(float(ss[j]),X[j],w,*c[j])
    return best
def template(v,t,m,tc):
    """(frequency, magnitude at 400 phases, scatter, points in eclipse) or None"""
    base=np.ptp(t); f0=1/v['P']; st=(.12 if v['type']!='EA' else .03)/base/f0; fs=f0*(1+np.arange(-4e-5,4e-5,st)); XX=np.linspace(0,1,400,endpoint=False)
    if v['type']=='EA':
        med=np.median(m); lo=1.4826*np.median(abs(m-med)); q=np.clip(m,med-3*lo,None)       # a bright outlier cannot be an eclipse
        q=q-med; R=[fitEA(((t-tc)*f)%1,q) for f in fs]; j=int(np.argmin([r[0] for r in R])); f=fs[j]; _,p,w,l,d1,d2=R[j]
        if not np.isfinite(R[j][0]): return None
        G=med+l+d1*dip(XX-p,w)+d2*dip(XX-p-.5,w); ph=((t-tc)*f)%1; res=m-np.interp(ph,XX,G,period=1); nin=int((dip(ph-p,w)>.5).sum())
        if nin<5: return None
    else:
        K=4; f=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,2),m)[1] for q in fs]))]; fs=f+np.linspace(-1,1,21)*.12/base; f=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,K),m)[1] for q in fs]))]
        c,_=vc.rob(vc.design((t-tc)*f,K),m); res=m-vc.design((t-tc)*f,K)@c; G=vc.design(XX,K)@c; nin=0
    sd=max(1.4826*np.median(abs(res-np.median(res))),.1); return f,np.clip(G,v['max']-1,v['max']+v['amp']+1),sd,nin
def clock(R,plate,tg,lam=430.,types=('EA','EB','EW'),pad=5000):
    from astropy.time import Time
    out={}; tl=Time(json.load(open(R+'/show/plates.json'))[plate][2].rstrip('Z')).jd; se=re.match('[a-z]+',plate)[0]; no=int(plate[len(se):]); INFO.clear()
    for v in json.load(open(R+'/show/ebvars.json')):
        if plate not in v['plates'] or v['type'] not in types: continue
        r=curve(v['name']); own=[x for x in r if x['series']==se and int(x['plate_number'])==no]
        if not own or not own[0]['magcal_magdep']: continue
        m0=float(own[0]['magcal_magdep']); r=[x for x in r if x['series'] not in vc.NONBLUE and not(x['series']==se and int(x['plate_number'])==no) and abs(float(x['date_jd'])-tl)>.5]
        t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days'))
        g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(t>tg[0]-pad)&(t<tg[-1]+pad)&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5)
        g=vc.shallow(m,vc.arr(r,'limiting_mag_local'),g); l0=float(own[0]['limiting_mag_local'] or json.load(open(R+'/show/plates.json'))[plate][4])
        if g.sum()<(150 if v['type']=='EA' else 40): continue
        tc=.5*(tg[0]+tg[-1]); z=template(v,t[g],m[g],tc)
        if z is None: continue
        f,G,sd,nin=z; amp=np.ptp(G)
        if amp<2*sd or l0-np.median(G)>vc.DEPTH: continue
        if lam>500: G=G+.1; sd=np.hypot(sd,.1)
        L=G[(((tg-tc)*f)%1*400).astype(int)%400]; l=.93*np.exp(-.5*((m0-L)/sd)**2)/sd/2.507+.07/6; out[v['name']]=(np.log(l),v['type'])
        INFO[v['name']]=(v['type'],1/f,float(amp),float(sd),int(g.sum()),nin,m0,float(np.median(G)))
    return out
