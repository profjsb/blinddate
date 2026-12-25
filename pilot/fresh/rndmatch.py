"""Blind asteroid clock with the night comb, for a plate whose site is not assumed (Massachusetts, Arequipa and Bloemfontein are all tried).
Matching and score as in astmatch.py; tracks are stored only where an asteroid is on the plate.
usage: rndmatch.py R plate Vlim [-ctl mirror|flip|rot] [-nocomb] [-site 0]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,glob,numpy as np
a=sys.argv; R0,p,Vl=bdpaths.root(a[1]),a[2],float(a[3]); CT=a[a.index('-ctl')+1] if '-ctl' in a else ''; COMB='-nocomb' not in a; SITES=[(42.4,-71.3),(-16.4,-71.5),(-29.0,26.4)]
if '-site' in a: SITES=[SITES[int(a[a.index('-site')+1])]]
OUT=a[a.index('-o')+1] if '-o' in a else f'{R0}/show/rm_{p}{"_"+CT if CT else ""}.json'
import astprop as A
from astropy.time import Time; from astropy.coordinates import get_body_barycentric; from scipy.spatial import cKDTree; from scipy.interpolate import CubicHermiteSpline
P=json.load(open(R0+'/show/plates.json'))[p]; z=np.load(f'{R0}/show/ref_{p}.npz'); T,R,V,H,G,N=[z[k] for k in('T','R','V','H','G','names')]; D={}; ncat=nf=nb=0
for f in glob.glob(f'{R0}/show/{p}/*_*.json'):
    d=json.load(open(f)); nf+=1
    if not isinstance(d,list): nb+=1; continue
    for x in d:
        if not x[2]: continue
        k=(round(float(x[0]),1),round(float(x[1]),1))
        if x[4]: ncat+=k not in D; D[k]=None
        else: D.setdefault(k,(float(x[2]),float(x[3]),float(x[5] or 99)))
C=np.array([v for v in D.values() if v is not None]); ra0,de0=P[0],P[1]
def tan(ra,de):
    q,d=np.radians(ra-ra0),np.radians(de); d0=np.radians(de0); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(q); return np.degrees(np.cos(d)*np.sin(q)/c)*3600,np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(q))/c)*3600
X,Y=tan(C[:,0],C[:,1]); X=-X if CT in('mirror','rot') else X; Y=-Y if CT in('flip','rot') else Y
tr=cKDTree(np.c_[X,Y]); nn=np.array([len(q) for q in tr.query_ball_point(np.c_[X,Y],60)]); ok=nn<4; X,Y=X[ok],Y[ok]; rho=len(X)/(np.ptp(X)*np.ptp(Y)); tr=cKDTree(np.c_[X,Y]); x0,x1,y0,y1=X.min(),X.max(),Y.min(),Y.max()
tg=np.arange(T[1],T[-2],.125); TT=Time(tg,format='jd',scale='tdb'); E=(get_body_barycentric('earth',TT,ephemeris='builtin').xyz-get_body_barycentric('sun',TT,ephemeris='builtin').xyz).to('au').value.T; Rs=np.sqrt((E*E).sum(1)); Re=4.26352e-5
K=[];I=[];Q=[];VV=[]      # sparse geocentric light-time-corrected vectors
En=np.array([np.interp(T,tg,E[:,j]) for j in range(3)]).T; M=1.6*3600
for i in range(len(N)):
    q=R[:,i]-En; u=q/np.sqrt((q*q).sum(1))[:,None]; ra=np.degrees(np.arctan2(u[:,1],u[:,0])); de=np.degrees(np.arcsin(u[:,2])); dr=(ra-ra0+180)%360-180; g=(abs(dr)<60)&(abs(de-de0)<40); xx=np.full(len(T),1e9); yy=xx.copy(); xx[g],yy[g]=tan(dr[g]+ra0,de[g]); near=(xx>x0-M)&(xx<x1+M)&(yy>y0-M)&(yy<y1+M)
    if not near.any(): continue
    j=np.clip(np.searchsorted(T,tg)-1,0,len(T)-2); k=np.where(near[j]|near[j+1])[0]; s=CubicHermiteSpline(T,R[:,i],V[:,i]); r=s(tg[k]); d=r-E[k]; r=s(np.maximum(tg[k]-np.sqrt((d*d).sum(1))/A.AU_C,T[0])); q=r-E[k]; dl=np.sqrt((q*q).sum(1)); v=A.vmag(H[i],G[i],np.sqrt((r*r).sum(1)),dl,Rs[k]); g=v<Vl+.5
    K.append(k[g]); I.append(np.full(g.sum(),i)); Q.append(q[g]); VV.append(v[g])
K,I,Q,VV=np.concatenate(K),np.concatenate(I),np.concatenate(Q),np.concatenate(VV)
def sun(jd):
    n=jd-2451545.; g=np.radians(357.528+.9856003*n); l=np.radians(280.46+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g); e=np.radians(23.439-4e-7*n); return np.arctan2(np.cos(e)*np.sin(l),np.cos(l)),np.arcsin(np.sin(e)*np.sin(l))
def alt(jd,ra,de,lat,lon):
    st=np.radians((280.46061837+360.98564736629*(jd-2451545.)+lon)%360); la=np.radians(lat); return np.degrees(np.arcsin(np.sin(la)*np.sin(de)+np.cos(la)*np.cos(de)*np.cos(st-ra)))
TOL=12.; SIG=4.
class Site:
    def __init__(s,lat,lon):
        s.lat,s.lon=lat,lon; th=np.radians((280.46061837+360.98564736629*(tg[K]-2451545.)+lon)%360); la=np.radians(lat); q=Q-Re*np.c_[np.cos(la)*np.cos(th),np.cos(la)*np.sin(th),np.full(len(th),np.sin(la))]; u=q/np.sqrt((q*q).sum(1))[:,None]
        ra=np.degrees(np.arctan2(u[:,1],u[:,0])); x,y=tan((ra-ra0+180)%360-180+ra0,np.degrees(np.arcsin(u[:,2]))); o=np.lexsort((K,I)); k,i,x,y,v=K[o],I[o],x[o],y[o],VV[o]
        g=np.where((i[1:]==i[:-1])&(k[1:]==k[:-1]+1)&(x[:-1]>x0)&(x[:-1]<x1)&(y[:-1]>y0)&(y[:-1]<y1))[0]; g=g[np.argsort(k[g],kind='stable')]
        s.k,s.i,s.x,s.y,s.X,s.Y,s.v=k[g],i[g],x[g],y[g],x[g+1],y[g+1],v[g]; s.st=np.searchsorted(s.k,np.arange(len(tg)+1)); s.pd=.75/(1+np.exp((s.v-Vl+.7)/.35))+.02
    def ok(s,t):
        if not COMB: return np.ones(np.shape(t),bool)
        r,d=sun(t); return (alt(t,r,d,s.lat,s.lon)<-12)&(alt(t,np.radians(ra0),np.radians(de0),s.lat,s.lon)>20)
    def events(s):
        L=np.hypot(s.X-s.x,s.Y-s.y); B=tr.query_ball_point(np.c_[(s.x+s.X)/2,(s.y+s.Y)/2],L/2+TOL); n=np.array([len(b) for b in B]); e=np.repeat(np.arange(len(B)),n)
        if not len(e): return np.array([])
        j=np.concatenate([np.array(b,int) for b in B if len(b)]); ax,ay=s.X[e]-s.x[e],s.Y[e]-s.y[e]; cx,cy=X[j]-s.x[e],Y[j]-s.y[e]; f=np.clip((cx*ax+cy*ay)/np.maximum(L[e]**2,1e-9),0,1); m=np.hypot(cx-f*ax,cy-f*ay)<TOL; return tg[s.k[e]][m]+f[m]*.125
    def score(s,t,full=False):
        k=min(int((t-tg[0])/.125),len(tg)-2); f=(t-tg[k])/.125; a,b=s.st[k],s.st[k+1]
        if a==b: return (0.,[]) if full else 0.
        x=s.x[a:b]*(1-f)+s.X[a:b]*f; y=s.y[a:b]*(1-f)+s.Y[a:b]*f; d,j=tr.query(np.c_[x,y]); pd=s.pd[a:b]; ll=np.log1p(-pd+pd*np.exp(-.5*(d/SIG)**2)/(2*np.pi*SIG**2*rho))
        return (float(ll.sum()),[(str(N[q]),round(float(v),1),round(float(e),1),round(float(l),1)) for q,v,e,l in sorted(zip(s.i[a:b],s.v[a:b],d,ll),key=lambda o:-o[3])]) if full else ll.sum()
cand=[]; mean=[]; W=[Site(*q) for q in SITES]
for n,s in enumerate(W):
    e=s.events(); u=np.unique(np.round(e*144)/144); u=u[(u>tg[0])&(u<tg[-1])]; u=u[s.ok(u)]; sc=np.array([s.score(t) for t in u]); mean.append(len(s.k)/len(tg)); o=np.argsort(-sc); top=[]
    for q in o:
        if all(abs(u[q]-t)>.25 for _,t,_ in top):
            tt=u[q]+np.arange(-30,31)/1440.; tt=tt[s.ok(tt)&(tt>tg[0])&(tt<tg[-1])]; ss=[s.score(t) for t in tt]; top.append((float(max(ss)),float(tt[int(np.argmax(ss))]),n))
        if len(top)>=12: break
    cand+=top
cand.sort(reverse=True); top=[]
for c in cand:
    if all(abs(c[1]-t[1])>.25 for t in top): top.append(c)
tru=Time(P[2].rstrip('Z')).jd; inw=bool(tg[0]<=tru<=tg[-1]); out=dict(plate=p,ctl=CT,vlim=Vl,window=[float(tg[0]),float(tg[-1])],logged=tru,log_in_window=inw,n_uncat=len(X),dens_uncat=float(rho*3600**2),ncat=ncat,files=nf,bad_files=nb,mean_on_plate=float(np.mean(mean)),top=top[:12])
if top:
    s=W[top[0][2]]; t=top[0][1]; g=np.arange(-240,241)/1440.; g=g[(t+g>tg[0])&(t+g<tg[-1])]; ss=np.array([s.score(t+x) for x in g]); pr=np.exp(ss-ss.max()); pr/=pr.sum(); mu=float((pr*g).sum()); F=s.score(t,True)[1]
    out.update(best=t+mu,sd_min=float(np.sqrt((pr*(g-mu)**2).sum())*1440),peak=top[0][0],margin=top[0][0]-(top[1][0] if len(top)>1 else 0.),site=top[0][2],matches=F,nmatch=sum(q[2]<TOL for q in F))
    if inw and not CT:
        S=[(max(s.score(tru+x) for x in np.arange(-20,21)/1440. if tg[0]<tru+x<tg[-1]),n) for n,s in enumerate(W)]; b=max(S); out.update(score_at_log=float(b[0]),at_log=W[b[1]].score(tru,True)[1],night_at_log=[bool(s.ok(np.array([tru]))[0]) for s in W])
    print(p,CT or 'real','win',Time(tg[0],format='jd').iso[:10],Time(tg[-1],format='jd').iso[:10],'uncat/deg2 %.0f on plate %.1f'%(rho*3600**2,np.mean(mean)),'| peak %.1f margin %.1f match %d/%d best %s +-%.0f min'%(out['peak'],out['margin'],out['nmatch'],len(F),Time(out['best'],format='jd').iso[:16],out['sd_min']),'' if CT else '| minus log %+.4f d'%(out['best']-tru)+(' score at log %.1f'%out['score_at_log'] if 'score_at_log' in out else ' log outside window'))
json.dump(out,open(OUT,'w'))
