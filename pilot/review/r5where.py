"""PROTOCOL-review5.md, check 5: how well could precise asteroid positions say where on Earth a camera stood? Full Jacobian of the asteroids' directions in time, latitude and longitude,
for real asteroids near opposition and random observers. usage: r5where.py [fields]"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import json,numpy as np, astprop as A; from astropy.time import Time; from astropy.coordinates import get_body_barycentric
NF=int(sys.argv[1]) if len(sys.argv)>1 else 4000; SIG=.010; RE=4.26352e-5; KM=6378.14; rg=np.random.default_rng(20270601); E,N=A.elements(bdpaths.DATA,15.5); print('asteroids',len(E)); R={2:[],3:[],5:[]}; Cn={2:[],3:[],5:[]}; TS={2:[],3:[],5:[]}; AX={2:[],3:[],5:[]}
def obs(jd,la,lo):
    th=np.radians((280.46061837+360.98564736629*(jd-2451545.)+np.degrees(lo))%360); return RE*np.array([np.cos(la)*np.cos(th),np.cos(la)*np.sin(th),np.sin(la)])
earth=lambda jd:(lambda T:(get_body_barycentric('earth',T,ephemeris='builtin').xyz-get_body_barycentric('sun',T,ephemeris='builtin').xyz).to('au').value)(Time(jd,format='jd',scale='tdb'))
dates=2433282.5+rg.uniform(0,25567,NF//40)
for jd in dates:
    r,v=A.state(E,np.full(len(E),jd)); e=earth(jd); ev=(earth(jd+.5)-earth(jd-.5)); u,D=A.astrometric(r,v,e); V=A.vmag(E[:,7],E[:,8],np.sqrt((r*r).sum(1)),D,np.sqrt(e@e)); ra=np.degrees(np.arctan2(u[:,1],u[:,0]))%360; de=np.degrees(np.arcsin(u[:,2])); s=np.degrees(np.arctan2(e[1],e[0]))%360      # Sun is opposite to e, so opposition is the direction of e
    eps=np.radians(23.439)
    for _ in range(40):
        lam=np.radians(np.degrees(np.arctan2(np.dot(e,[0,np.cos(eps),np.sin(eps)]),e[0]))+rg.uniform(-30,30)); be=np.radians(rg.uniform(-8,8)); c=np.array([np.cos(be)*np.cos(lam),np.cos(be)*np.sin(lam)*np.cos(eps)-np.sin(be)*np.sin(eps),np.cos(be)*np.sin(lam)*np.sin(eps)+np.sin(be)*np.cos(eps)]); r0,d0=np.degrees(np.arctan2(c[1],c[0]))%360,np.degrees(np.arcsin(c[2]))
        k=np.where((abs((ra-r0+180)%360-180)*np.cos(np.radians(d0))<1.5)&(abs(de-d0)<1.5))[0]
        if len(k)<2: continue
        for _ in range(500):      # observer who sees the field above 30 degrees
            la,lo=np.arcsin(rg.uniform(-1,1)),rg.uniform(-np.pi,np.pi); o=obs(jd,la,lo)/RE
            if o@c>.5: break
        else: continue
        k=k[np.argsort(V[k])]; ex=np.array([-np.sin(np.radians(r0)),np.cos(np.radians(r0)),0]); ey=np.cross(c,ex)
        def direc(t,la,lo):
            q=r[k]+v[k]*t-(e+ev*t)-obs(jd+t,la,lo); w=q/np.sqrt((q*q).sum(1))[:,None]; return np.c_[w@ex,w@ey]*206264.8
        h=(1/1440.,1e-3,1e-3); J=np.stack([(direc(*(np.array([0,la,lo])+np.eye(3)[i]*h[i]))-direc(*(np.array([0,la,lo])-np.eye(3)[i]*h[i])))/2/h[i] for i in range(3)],-1); J[:,:,2]/=np.cos(la)      # per radian on the ground
        for n in R:
            if len(k)<n: continue
            j=J[:n].reshape(-1,3); S=np.diag([1440*60/1.,1,1]); C=np.linalg.pinv(j.T@j)*SIG**2; g=C[1:,1:]*KM**2; w=np.linalg.eigvalsh(g); R[n].append(np.sqrt(w.sum())); AX[n].append((np.sqrt(w[0]),np.sqrt(w[1]))); TS[n].append(np.sqrt(C[0,0])*86400); jj=j*np.array([1/86400*30,10/KM,10/KM])/SIG; Cn[n].append(np.linalg.cond(jj))
for n in R:
    x=np.array(R[n]); a=np.array(AX[n]); print('%d asteroids: %d fields; ground error median %.0f km, 90%% %.0f km, below 10 km %.1f%%, below 100 km %.0f%%; short and long axis median %.0f and %.0f km; time error median %.1f s'%(n,len(x),np.median(x),np.quantile(x,.9),100*(x<10).mean(),100*(x<100).mean(),*np.median(a,0),np.median(TS[n])))
