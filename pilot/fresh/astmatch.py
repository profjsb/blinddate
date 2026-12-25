"""Blind asteroid clock. At every instant of the proper-motion window, compare the predicted positions of all bright asteroids with the
plate's uncatalogued detections; rank instants by log likelihood ratio (asteroids at time t) / (chance specks only).
usage: astmatch.py S plate Vlim [mirror|flip|rot]    controls: reflect the detections in x, in y, or both, about the plate centre"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,glob,csv,numpy as np
S,p,Vl=bdpaths.root(sys.argv[1]),sys.argv[2],float(sys.argv[3]); ctl=len(sys.argv)>4; import astprop as A
from astropy.time import Time; from astropy.coordinates import get_body_barycentric; from scipy.spatial import cKDTree
P=json.load(open(S+'/show/plates.json'))[p]; z=np.load(f'{S}/show/ref_{p}.npz'); T,R,V,H,G,N=[z[k] for k in('T','R','V','H','G','names')]
D={}; ncat=0
for f in glob.glob(f'{S}/show/{p}/*.json'):
    d=json.load(open(f))
    if isinstance(d,list):
        for x in d:
            if not x[2]: continue
            k=(round(float(x[0]),1),round(float(x[1]),1))
            if x[4]: ncat+=k not in D; D[k]=None
            else: D.setdefault(k,(float(x[2]),float(x[3]),float(x[5] or 99)))
C=np.array([v for v in D.values() if v is not None]); ra0,de0=P[0],P[1]
rr,dd=np.radians(C[:,0]),np.radians(C[:,1])
def tan(ra,de):
    a,d=np.radians(ra-ra0),np.radians(de); d0=np.radians(de0); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a); return np.degrees(np.cos(d)*np.sin(a)/c)*3600,np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a))/c)*3600
X,Y=tan(C[:,0],C[:,1]); CT=sys.argv[4] if ctl else ''; X=-X if CT in('mirror','rot') else X; Y=-Y if CT in('flip','rot') else Y
# drop clusters of junk (>=3 uncatalogued objects within 60")
tr=cKDTree(np.c_[X,Y]); nn=np.array([len(q) for q in tr.query_ball_point(np.c_[X,Y],60)]); ok=nn<4; X,Y,M=X[ok],Y[ok],C[ok,2]; w,h=np.ptp(X),np.ptp(Y); rho=len(X)/(w*h); tr=cKDTree(np.c_[X,Y])
print(p,'catalogued',ncat,'uncatalogued kept',len(X),'of',len(C),'density /deg2 %.1f'%(rho*3600**2),'span deg %.1f x %.1f'%(w/3600,h/3600))
# predicted tangent-plane tracks on a 3-h grid (cubic Hermite in heliocentric space), then linear between
from scipy.interpolate import CubicHermiteSpline
tg=np.arange(T[1],T[-2],.125); E=(get_body_barycentric('earth',Time(tg,format='jd',scale='tdb'),ephemeris='builtin').xyz-get_body_barycentric('sun',Time(tg,format='jd',scale='tdb'),ephemeris='builtin').xyz).to('au').value.T
LAT,LON=42.4,-71.3; th=np.radians((280.46061837+360.98564736629*(tg-2451545.)+LON)%360); Re=4.26352e-5   # observer on the ground (Cambridge / Oak Ridge), not at the Earth's centre
E=E+Re*np.c_[np.cos(np.radians(LAT))*np.cos(th),np.cos(np.radians(LAT))*np.sin(th),np.full(len(th),np.sin(np.radians(LAT)))]
n=len(N); PX=np.full((n,len(tg)),np.nan,np.float32); PY=PX.copy(); PV=PX.copy()
for i in range(n):
    r=CubicHermiteSpline(T,R[:,i],V[:,i])(tg); d=r-E; lt=np.sqrt((d*d).sum(1))/A.AU_C; r=CubicHermiteSpline(T,R[:,i],V[:,i])(np.maximum(tg-lt,T[0])); q=r-E; dl=np.sqrt((q*q).sum(1)); u=q/dl[:,None]
    ra=np.degrees(np.arctan2(u[:,1],u[:,0])); de=np.degrees(np.arcsin(u[:,2])); s=abs((ra-ra0+180)%360-180)<20; rh=np.sqrt((r*r).sum(1)); v=A.vmag(H[i],G[i],rh,dl,np.sqrt((E*E).sum(1)))
    x,y=tan((ra-ra0+180)%360-180+ra0,de); g=s&(abs(de-de0)<20)&(v<Vl+.5); PX[i,g],PY[i,g],PV[i,g]=x[g],y[g],v[g]
inn=(PX>X.min())&(PX<X.max())&(PY>Y.min())&(PY<Y.max()); print('window',Time(tg[0],format='jd').iso[:10],Time(tg[-1],format='jd').iso[:10],'mean number of predicted asteroids on the plate %.1f'%inn.sum(0).mean())
TOL=12.; SIG=4.
ev=[]   # (time, asteroid, detection, miss distance)
for i in range(n):
    for k in np.where(inn[i,:-1]&np.isfinite(PX[i,1:]))[0]:
        a=np.array([PX[i,k],PY[i,k]]); b=np.array([PX[i,k+1],PY[i,k+1]]); L=np.hypot(*(b-a));
        for j in tr.query_ball_point((a+b)/2,L/2+TOL):
            c=np.array([X[j],Y[j]])-a; f=np.clip((c@(b-a))/max(L*L,1e-9),0,1); m=np.hypot(*(c-f*(b-a)))
            if m<TOL: ev.append((tg[k]+f*.125,i,j,m,L/.125/24))
ev=np.array(ev); ev=ev[np.argsort(ev[:,0])]; print('single-asteroid coincidences',len(ev),'= one per %.1f d'%((tg[-1]-tg[0])/len(ev)))
def score(t,full=False):
    k=min(int((t-tg[0])/.125),len(tg)-2); f=(t-tg[k])/.125; i=np.where(inn[:,k]&np.isfinite(PX[:,k+1]))[0]; x=PX[i,k]*(1-f)+PX[i,k+1]*f; y=PY[i,k]*(1-f)+PY[i,k+1]*f; d,j=tr.query(np.c_[x,y]); pd=.75/(1+np.exp((PV[i,k]-Vl+.7)/.35))+.02
    ll=np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)/(2*np.pi*SIG**2*rho)); return (ll.sum(),[(N[a],round(float(PV[a,k]),1),round(float(q),1),int(b),round(float(l),1)) for a,q,b,l in sorted(zip(i,d,j,ll),key=lambda o:-o[3])]) if full else ll.sum()
# candidate instants: every coincidence, refined +-20 min
best=[]
for t in np.unique(np.round(ev[:,0]*144)/144):
    s=score(t)
    best.append((s,t))
best=np.array(best); o=np.argsort(-best[:,0]); top=[]
for q in o:
    if all(abs(best[q,1]-t)>.25 for _,t in top):
        tt=best[q,1]+np.arange(-30,31)/1440.; ss=[score(t) for t in tt]; top.append((max(ss),tt[int(np.argmax(ss))]))
    if len(top)>=12: break
top.sort(reverse=True); tru=Time(P[2].rstrip('Z')).jd
for s,t in top[:5]:
    f=score(t,True); hit=[q for q in f[1] if q[2]<TOL]; print('  lnL %.1f'%s,Time(t,format='jd').iso[:16],'minus logged: %+.3f d'%(t-tru),'matched',len(hit),'of',len(f[1]),[(q[0],q[1],q[2]) for q in hit][:9])
s,t=top[0]; g=np.arange(-240,241)/1440.; ss=np.array([score(t+x) for x in g]); pr=np.exp(ss-ss.max()); pr/=pr.sum(); mu=(pr*g).sum(); sd=np.sqrt((pr*(g-mu)**2).sum()); print('best %s +- %.1f min; minus logged %+.1f min; margin over next %.1f'%(Time(t+mu,format='jd').iso[:16],sd*1440,(t+mu-tru)*1440,top[0][0]-top[1][0]), 'score at logged time %.1f'%score(tru))
json.dump(dict(plate=p,ctl=ctl,best=t+mu,sd_min=sd*1440,logged=tru,top=[(float(a),float(b)) for a,b in top],n_uncat=len(X),window=[tg[0],tg[-1]],matches=score(t,True)[1],xy=[[float(X[q[3]]),float(Y[q[3]])] for q in score(t,True)[1]],mean_on_plate=float(inn.sum(0).mean())),open(f'{S}/show/match_{p}{"_"+CT if ctl else ""}.json','w'))
