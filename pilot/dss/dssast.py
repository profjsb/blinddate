"""Which known asteroids (H < 15.5) cross each DSS image during its star-motion window. One backward integration of all orbits from their JPL epoch, 2-day steps;
states are kept at every step that puts an asteroid within REACH of an image and brighter than VMAX.
usage: dssast.py DIR FIT.json OUT.npz [nsig=4] [betamax=15] [-log: +-3 d around the header date only]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,time,numpy as np
S=bdpaths.DATA; import astprop as A
from concurrent.futures import ProcessPoolExecutor
from astropy.time import Time; from astropy.coordinates import get_body_barycentric,SkyCoord
VMAX,REACH=19.,.95
def helio_earth(t):
    T=Time(t,format='jd',scale='tdb'); return (get_body_barycentric('earth',T,ephemeris='builtin').xyz-get_body_barycentric('sun',T,ephemeris='builtin').xyz).to('au').value.T
def scan(a):
    E,idx,C,J0,J1=a; r,v=A.state(E); ep=E[0,0]; h=2.; t,P=A.planets(ep,J0.min()-3,-h); tw=t[::2]; r,v=np.ascontiguousarray(r).copy(),np.ascontiguousarray(v).copy(); cR=np.cos(np.radians(REACH)); out=[]
    first=int(np.argmax(tw<=J1.max()+2)); Eh=helio_earth(tw[first:]); A.steps(r,v,P[:2*first+1],A.GM,A.K2,-h)
    for k in range(first,(len(t)-1)//2):
        on=np.where((tw[k]>=J0-1)&(tw[k]<=J1+1))[0]
        if len(on):
            e=Eh[k-first]; u,D=A.astrometric(r,v,e); near=u@C[on].T>cR; q=np.where(near.any(1))[0]
            if len(q):
                V=A.vmag(E[q,7],E[q,8],np.sqrt((r[q]**2).sum(1)),D[q],np.sqrt(e@e)); aa,bb=np.where(near[q]&(V[:,None]<VMAX))
                for x,y in zip(aa,bb): out.append((on[y],idx[q[x]],tw[k],V[x],*r[q[x]],*v[q[x]]))
        A.steps(r,v,P[2*k:2*k+3],A.GM,A.K2,-h)
    return np.array(out).reshape(-1,10)
if __name__=='__main__':
    D,fit,out=map(bdpaths.root,sys.argv[1:4]); x=[a for a in sys.argv[4:] if a[0]!='-']; ns=float(x[0]) if x else 4.; bm=float(x[1]) if len(x)>1 else 15.; LOG='-log' in sys.argv; t0=time.time()
    from dssshow import year
    R=[r for r in json.load(open(fit)) if 't' in r]; b=SkyCoord([r['ra'] for r in R],[r['dec'] for r in R],unit='deg').barycentrictrueecliptic.lat.deg; R=[r for r,z in zip(R,b) if abs(z)<bm]
    J=lambda y:2451545+(y-2000)*365.25; s=np.array([max(r['formal'],r['jack'],.05) for r in R]); c=np.array([year(r['DATE-OBS']) if LOG else r['t'] for r in R]); w=np.full(len(R),3/365.25) if LOG else ns*s; J0,J1=J(c-w),J(c+w)
    ra,de=np.radians([r['ra'] for r in R]),np.radians([r['dec'] for r in R]); C=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; E,N=A.elements(S,15.5); Q=[]
    for e in np.unique(E[:,0]):
        i=np.where(E[:,0]==e)[0]; Q+=[(E[k],k,C,J0,J1) for k in np.array_split(i,max(1,min(40,len(i)//600+1)))]
    with ProcessPoolExecutor(10) as ex: O=np.concatenate(list(ex.map(scan,Q)))
    np.savez_compressed(out,hits=O,ids=[r['id'] for r in R],J0=J0,J1=J1,names=np.array(N),HG=E[:,7:9]); print('images',len(R),'asteroids',len(E),'jobs',len(Q),'kept states',len(O),round(time.time()-t0),'s')
