"""Integrate numbered/named asteroids (H < Hmax) from their JPL epoch back to a plate's date window with the Sun and eight planets,
and keep every daily state that puts the asteroid within R deg of the field and brighter than Vmax.
usage: astprop.py S out.npz ra dec R Vmax Hmax jd0 jd1"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,warnings
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings('ignore')
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,get_body_barycentric_posvel
from numba import njit
AU_C=173.144632674   # au/day
K2=0.01720209895**2
MASS=dict(mercury=1/6023600.,venus=1/408523.71,**{'earth-moon-barycenter':1/328900.56},mars=1/3098708.,jupiter=1/1047.3486,saturn=1/3497.898,uranus=1/22902.98,neptune=1/19412.24)
EPS=np.radians(84381.448/3600); ROT=np.array([[1,0,0],[0,np.cos(EPS),-np.sin(EPS)],[0,np.sin(EPS),np.cos(EPS)]])
def elements(S,Hmax):
    d=json.load(open(S+'/dens/sbdb.json')); F=d['fields']; ix={k:i for i,k in enumerate(F)}
    R=[r for r in d['data'] if r[ix['H']] and float(r[ix['H']])<Hmax and float(r[ix['a']] or 99)<6 and float(r[ix['epoch']])>2460000 and all(r[ix[k]] for k in('e','a','i','om','w','ma','epoch'))]
    A=np.array([[float(r[ix[k]]) for k in('epoch','e','a','i','om','w','ma','H')]+[float(r[ix['G']] or .15)] for r in R]); return A,[r[ix['pdes']]+' '+(r[ix['name']] or '') for r in R]
def state(A,t=None):
    """heliocentric equatorial J2000 state from elements (two-body to time t if given)"""
    ep,e,a,i,om,w,ma=A[:,:7].T; n=np.sqrt(K2/a**3); M=np.radians(ma)+(0 if t is None else n*(t-ep)); M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(12): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=a*(np.cos(E)-e); y=a*np.sqrt(1-e*e)*np.sin(E); r=a*(1-e*np.cos(E)); vx=-a*a*n/r*np.sin(E); vy=a*a*n/r*np.sqrt(1-e*e)*np.cos(E)
    i,om,w=np.radians(i),np.radians(om),np.radians(w); P=np.array([np.cos(w)*np.cos(om)-np.sin(w)*np.sin(om)*np.cos(i),np.cos(w)*np.sin(om)+np.sin(w)*np.cos(om)*np.cos(i),np.sin(w)*np.sin(i)]); Q=np.array([-np.sin(w)*np.cos(om)-np.cos(w)*np.sin(om)*np.cos(i),-np.sin(w)*np.sin(om)+np.cos(w)*np.cos(om)*np.cos(i),np.cos(w)*np.sin(i)])
    return (ROT@(P*x+Q*y)).T,(ROT@(P*vx+Q*vy)).T
def planets(jd0,jd1,h):
    """heliocentric planet positions on the half-step grid"""
    t=np.arange(jd0,jd1+h,h/2) if h>0 else np.arange(jd0,jd1+h,h/2); T=Time(t,format='jd',scale='tdb')
    s=get_body_barycentric('sun',T,ephemeris='builtin').xyz.to('au').value.T; P=[]
    for b in MASS: P.append(get_body_barycentric(b,T,ephemeris='builtin').xyz.to('au').value.T-s)
    return t,np.array(P).transpose(1,0,2)     # time, body, xyz
GM=np.array(list(MASS.values()))*K2
@njit(fastmath=True,cache=True)
def steps(r,v,P,GMs,K,hh):
    # RK4 over the given half-step planet grid, one asteroid at a time
    n=(len(P)-1)//2; nb=P.shape[1]; q=np.empty((len(P),nb,3))
    for a in range(len(P)):
        for b in range(nb):
            c=(P[a,b,0]**2+P[a,b,1]**2+P[a,b,2]**2)**1.5
            for m in range(3): q[a,b,m]=P[a,b,m]/c
    A=np.empty(3); kr=np.empty((4,3)); kv=np.empty((4,3)); x=np.empty(3); u=np.empty(3)
    for i in range(len(r)):
        for k in range(n):
            for s in range(4):
                w=0. if s==0 else (.5 if s<3 else 1.); g=2*k+(0 if s==0 else (1 if s<3 else 2))
                for m in range(3):
                    x[m]=r[i,m]+(hh*w*kr[s-1,m] if s else 0.); u[m]=v[i,m]+(hh*w*kv[s-1,m] if s else 0.)
                c=-K/(x[0]**2+x[1]**2+x[2]**2)**1.5
                for m in range(3): A[m]=c*x[m]
                for b in range(nb):
                    d0=P[g,b,0]-x[0]; d1=P[g,b,1]-x[1]; d2=P[g,b,2]-x[2]; e=1/(d0*d0+d1*d1+d2*d2)**1.5
                    A[0]+=GMs[b]*(d0*e-q[g,b,0]); A[1]+=GMs[b]*(d1*e-q[g,b,1]); A[2]+=GMs[b]*(d2*e-q[g,b,2])
                for m in range(3): kr[s,m]=u[m]; kv[s,m]=A[m]
            for m in range(3):
                r[i,m]+=hh/6*(kr[0,m]+2*kr[1,m]+2*kr[2,m]+kr[3,m]); v[i,m]+=hh/6*(kv[0,m]+2*kv[1,m]+2*kv[2,m]+kv[3,m])
def acc(r,p):
    a=-K2*r/((r*r).sum(1)**1.5)[:,None]
    for g,q in zip(GM,p): d=q-r; a+=g*(d/((d*d).sum(1)**1.5)[:,None]-q/(q@q)**1.5)
    return a
def vmag(H,G,r,D,R):
    c=np.clip((r*r+D*D-R*R)/(2*r*D),-1,1); al=np.arccos(c); t=np.tan(al/2); f1=np.exp(-3.33*t**.63); f2=np.exp(-1.87*t**1.22); return H+5*np.log10(r*D)-2.5*np.log10((1-G)*f1+G*f2)
def astrometric(r,v,E):
    """light-time corrected direction; r,v heliocentric, E Earth heliocentric"""
    d=r-E; lt=np.sqrt((d*d).sum(1))/AU_C; a=-K2*r/((r*r).sum(1)**1.5)[:,None]; q=r-v*lt[:,None]+.5*a*lt[:,None]**2-E; D=np.sqrt((q*q).sum(1)); return q/D[:,None],D
def run(a):
    A,idx,ra,de,Rf,Vmax,jd0,jd1,h=a; r,v=state(A); ep=A[0,0]; t,P=planets(ep,min(jd0,ep)-1,-h) if jd0<ep else planets(ep,jd1+1,h); s=np.sign(-1 if jd0<ep else 1); hh=s*h
    c=np.array([np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]); cR=np.cos(np.radians(Rf)); out=[]
    win=(t[::2]>=jd0-h)&(t[::2]<=jd1+h); tw=t[::2]; TT=Time(tw[win],format='jd',scale='tdb'); Eh=np.zeros((len(tw),3)); Eh[win]=(get_body_barycentric('earth',TT,ephemeris='builtin').xyz-get_body_barycentric('sun',TT,ephemeris='builtin').xyz).to('au').value.T
    n=(len(t)-1)//2; first=int(np.argmax(win)); r=np.ascontiguousarray(r).copy(); v=np.ascontiguousarray(v).copy(); steps(r,v,P[:2*first+1],GM,K2,hh)   # coast to the window
    for k in range(first,n+1):
        if not win[k]: break
        u,D=astrometric(r,v,Eh[k]); near=np.where(u@c>cR)[0]
        if len(near):
            rr=np.sqrt((r[near]**2).sum(1)); V=vmag(A[near,7],A[near,8],rr,D[near],np.sqrt(Eh[k]@Eh[k])); g=V<Vmax
            for j,vv in zip(near[g],V[g]): out.append(np.r_[idx[j],tw[k],r[j],v[j],vv])
        if k<n: steps(r,v,P[2*k:2*k+3],GM,K2,hh)
    return np.array(out).reshape(-1,9)
if __name__=='__main__':
    S,o=map(bdpaths.root,sys.argv[1:3]); ra,de,Rf,Vmax,Hmax,jd0,jd1=map(float,sys.argv[3:10]); A,N=elements(S,Hmax); ids=np.arange(len(A)); jobs=[]
    for e in np.unique(A[:,0]):
        m=np.where(A[:,0]==e)[0]
        for c in np.array_split(m,max(1,min(6,len(m)//300+1))): jobs.append((A[c],ids[c],ra,de,Rf,Vmax,jd0,jd1,2.))
    with ProcessPoolExecutor(6) as ex: R=np.vstack(list(ex.map(run,jobs)))
    np.savez(o,R=R,names=np.array(N)); print('asteroids',len(A),'jobs',len(jobs),'states kept',len(R),'distinct',len(np.unique(R[:,0])))
