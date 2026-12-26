"""PROTOCOL-review9.md, check 1: the camera locations of r5where.py with asteroid orbits integrated under the Sun and eight planets, beside the two-body ones, field by field.
usage: r9where.py orbits [workers]   integrates to the dates -> DATA/rv9/orbits.npz        r9where.py fields [workers]   the errors on the ground for both"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import numpy as np, astprop as A; from astropy.time import Time; from astropy.coordinates import get_body_barycentric; from concurrent.futures import ProcessPoolExecutor
SEED=20270601; ND=100; PER=40; SIG=.010; RE=4.26352e-5; KM=6378.14; O=bdpaths.DATA+'/rv9'; EPS=np.radians(23.439); NS=(2,3,5)
def dates(): return 2433282.5+np.random.default_rng(SEED).uniform(0,25567,ND)
def integrate(a):
    """states at the dates, from elements of one epoch; 2-day steps, then one short step onto each date"""
    E,D,h=a; r,v=(np.ascontiguousarray(x).copy() for x in A.state(E)); ep=float(E[0,0]); o=np.argsort(-D); out=np.empty((len(D),len(E),6)); t=ep
    for j in o:
        n=int((t-D[j])//h)
        if n>0: _,P=A.planets(t,t-n*h,-h); A.steps(r,v,P[:2*n+1],A.GM,A.K2,-h); t-=n*h
        q,w=r.copy(),v.copy(); d=D[j]-t
        if abs(d)>1e-9: s=t+d*np.array([0,.5,1]); T=Time(s,format='jd',scale='tdb'); S=get_body_barycentric('sun',T,ephemeris='builtin').xyz.to('au').value.T; P=np.array([get_body_barycentric(b,T,ephemeris='builtin').xyz.to('au').value.T-S for b in A.MASS]).transpose(1,0,2); A.steps(q,w,P,A.GM,A.K2,d)
        out[j]=np.c_[q,w]
    return out
earth=lambda jd:(lambda T:(get_body_barycentric('earth',T,ephemeris='builtin').xyz-get_body_barycentric('sun',T,ephemeris='builtin').xyz).to('au').value)(Time(jd,format='jd',scale='tdb'))
def obs(jd,la,lo):
    th=np.radians((280.46061837+360.98564736629*(jd-2451545.)+np.degrees(lo))%360); return RE*np.array([np.cos(la)*np.cos(th),np.cos(la)*np.sin(th),np.sin(la)])
def ground(r,v,e,ev,jd,la,lo,ex,ey,n):
    """(error on the ground, short axis, long axis) in km from the n asteroids given: covariance of time, latitude and longitude"""
    def direc(t,a,b): q=r+v*t-(e+ev*t)-obs(jd+t,a,b); w=q/np.sqrt((q*q).sum(1))[:,None]; return np.c_[w@ex,w@ey]*206264.8
    h=(1/1440.,1e-3,1e-3); z=np.array([0,la,lo]); J=np.stack([(direc(*(z+np.eye(3)[i]*h[i]))-direc(*(z-np.eye(3)[i]*h[i])))/2/h[i] for i in range(3)],-1); J[:,:,2]/=np.cos(la); j=J[:n].reshape(-1,3); w=np.linalg.eigvalsh(np.linalg.pinv(j.T@j)[1:,1:]*(SIG*KM)**2); return np.sqrt(w.sum()),np.sqrt(w[0]),np.sqrt(w[1])
def day(a):
    """both kinds of orbit on the 40 fields of one date"""
    i,jd,E,S=a; e=earth(jd); ev=earth(jd+.5)-earth(jd-.5); out=[]; K=[A.state(E,np.full(len(E),jd)),(S[:,:3],S[:,3:])]; X=[]
    for r,v in K: u,D=A.astrometric(r,v,e); X.append((r,v,u,A.vmag(E[:,7],E[:,8],np.sqrt((r*r).sum(1)),D,np.sqrt(e@e)),np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2]))))
    near=X[1][3]<18; off=np.degrees(np.arccos(np.clip((X[0][2][near]*X[1][2][near]).sum(1),-1,1)))*60
    for f in range(PER):
        rg=np.random.default_rng([SEED,i,f]); lam=np.arctan2(np.dot(e,[0,np.cos(EPS),np.sin(EPS)]),e[0])+np.radians(rg.uniform(-30,30)); be=np.radians(rg.uniform(-8,8)); c=np.array([np.cos(be)*np.cos(lam),np.cos(be)*np.sin(lam)*np.cos(EPS)-np.sin(be)*np.sin(EPS),np.cos(be)*np.sin(lam)*np.sin(EPS)+np.sin(be)*np.cos(EPS)]); r0,d0=np.degrees(np.arctan2(c[1],c[0]))%360,np.degrees(np.arcsin(c[2]))
        for _ in range(500):
            la,lo=np.arcsin(rg.uniform(-1,1)),rg.uniform(-np.pi,np.pi)
            if obs(jd,la,lo)/RE@c>.5: break
        else: continue
        ex=np.array([-np.sin(np.radians(r0)),np.cos(np.radians(r0)),0]); ey=np.cross(c,ex); row=[]
        for r,v,u,V,ra,de in X:
            k=np.where((abs((ra-r0+180)%360-180)*np.cos(np.radians(d0))<1.5)&(abs(de-d0)<1.5))[0]; k=k[np.argsort(V[k])]; row+=[ground(r[k[:n]],v[k[:n]],e,ev,jd,la,lo,ex,ey,n) if len(k)>=n else (np.nan,)*3 for n in NS]
        out.append(row)
    return np.array(out),np.quantile(off,[.5,.9])
if __name__=='__main__':
    M=sys.argv[1]; W=int(sys.argv[2]) if len(sys.argv)>2 else 10; os.makedirs(O,exist_ok=True); E,N=A.elements(bdpaths.DATA,15.5); D=dates()
    if M=='orbits':
        J=[]; I=[]
        for ep in np.unique(E[:,0]):
            for c in np.array_split(np.where(E[:,0]==ep)[0],max(1,int((E[:,0]==ep).sum()//1500))): J.append((E[c],D,2.)); I.append(c)
        S=np.empty((ND,len(E),6))
        with ProcessPoolExecutor(W) as ex:
            for c,s in zip(I,ex.map(integrate,J)): S[:,c]=s
        np.savez(O+'/orbits.npz',S=S.astype('f8'),D=D); print('asteroids',len(E),'epochs',len(np.unique(E[:,0])),'pieces',len(J))
    if M=='fields':
        S=np.load(O+'/orbits.npz')['S']
        with ProcessPoolExecutor(W) as ex: Z=list(ex.map(day,((i,D[i],E,S[i]) for i in range(ND))))
        R=np.concatenate([z[0] for z in Z]); q=np.array([z[1] for z in Z]); far=np.argsort(D)[:20]; print('fields',len(R),'; asteroids brighter than 18: two-body place off by %.1f arcmin in the median (90%% %.0f); on the 20 earliest dates %.1f'%(np.median(q[:,0]),np.median(q[:,1]),np.median(q[far,0])))
        for a,name in enumerate(('two-body','integrated')):
            for b,n in enumerate(NS): x=R[:,3*a+b]; k=np.isfinite(x[:,0]); x=x[k]; print('%-10s %d asteroids: %d fields; ground error median %.1f km, 90%% %.0f km, below 10 km %.1f%%; short and long axis %.0f and %.0f km'%(name,n,k.sum(),np.median(x[:,0]),np.quantile(x[:,0],.9),100*(x[:,0]<10).mean(),*np.median(x[:,1:],0)))
        rg=np.random.default_rng(1)
        for b,n in enumerate(NS):
            x,y=R[:,b,0],R[:,3+b,0]; k=np.isfinite(x)&np.isfinite(y); x,y=x[k],y[k]; d=[]
            for _ in range(2000): j=rg.integers(0,len(x),len(x)); d.append(np.median(y[j])/np.median(x[j]))
            print('%d asteroids: ratio of the medians, integrated over two-body %.3f (95%% %.3f-%.3f)'%(n,np.median(y)/np.median(x),*np.quantile(d,[.025,.975])))
