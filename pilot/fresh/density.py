"""Clock objects per square degree vs limiting magnitude: asteroids (JPL orbits, two-body, many random dates, field near opposition),
variables from AAVSO VSX. Asteroids also vs ecliptic latitude."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,numpy as np
S=bdpaths.arg(); import astprop as A
from astropy.time import Time; from astropy.coordinates import get_body_barycentric
E,N=A.elements(S,15.5); rg=np.random.default_rng(5); M=np.arange(10,17.51,.5); BB=[0,5,10,15,20,30,45,90]; EPS=A.EPS
cnt=np.zeros((len(BB)-1,len(M))); T=Time(2415020.5+rg.uniform(0,36525,60),format='jd',scale='tdb'); half=30.   # within 30 deg of opposition longitude
for t in T:
    r,v=A.state(E,t.jd); e=(get_body_barycentric('earth',t,ephemeris='builtin').xyz-get_body_barycentric('sun',t,ephemeris='builtin').xyz).to('au').value
    d=r-e; D=np.sqrt((d*d).sum(1)); R=np.sqrt((r*r).sum(1)); V=A.vmag(E[:,7],E[:,8],R,D,np.sqrt(e@e)); u=d/D[:,None]
    x,y,z=u[:,0],np.cos(EPS)*u[:,1]+np.sin(EPS)*u[:,2],-np.sin(EPS)*u[:,1]+np.cos(EPS)*u[:,2]; lo=np.degrees(np.arctan2(y,x)); b=np.degrees(np.arcsin(z)); l0=np.degrees(np.arctan2(np.cos(EPS)*e[1]+np.sin(EPS)*e[2],e[0])); dl=(lo-l0+180)%360-180
    k=abs(dl)<half
    for i in range(len(BB)-1):
        q=k&(abs(b)>=BB[i])&(abs(b)<BB[i+1]); cnt[i]+=[(V[q]<m).sum() for m in M]
area=np.array([2*2*half*np.degrees(np.sin(np.radians(b1))-np.sin(np.radians(b0))) for b0,b1 in zip(BB,BB[1:])]); dens=cnt/len(T)/area[:,None]
print('asteroids per sq deg near opposition; columns V <',M[::2])
for i in range(len(BB)-1): print('|beta| %2d-%2d'%(BB[i],BB[i+1]),np.array2string(dens[i][::2],precision=4,suppress_small=True))
from astropy.coordinates import SkyCoord
def sep(ra,de,a,d): return np.degrees(np.arccos(np.clip(np.sin(np.radians(de))*np.sin(np.radians(d))+np.cos(np.radians(de))*np.cos(np.radians(d))*np.cos(np.radians(ra-a)),-1,1)))
def mc(ra,de): return de<-55 and (sep(ra,de,80.9,-69.8)<9 or sep(ra,de,13.2,-72.8)<6)     # Magellanic Clouds masked
def vsx(ks,amp=0,types=None):
    seen=set(); L=[]
    for k in ks:
        for l in open(f'{S}/dens/v_{k}.tsv',errors='ignore'):
            if not l.lstrip()[:1].isdigit(): continue
            f=[x.strip() for x in l.rstrip('\n').split('\t')]
            if len(f)<10 or f[0] in seen: continue
            try: mx=float(f[3]); ra,de=float(f[8]),float(f[9])
            except ValueError: continue
            try: mn=float(f[4]); a=mn if f[6]=='Y' or f[5]=='Y' else mn-mx
            except ValueError: a=np.nan
            if amp and not a>=amp: continue
            if not f[7]: continue
            seen.add(f[0])
            if not mc(ra,de): L.append((mx,ra,de))
    return np.array(L)
cls={'Mira':(('M',),0),'Classical Cepheid':(('DCEP','CEP'),0),'RR Lyrae':(('RRAB','RRC','RR'),0),'δ Scuti':(('HADS','SXPHE','DSCT'),.1),'Detached eclipsing':(('EA',),0)}
out={'M':M.tolist(),'beta':BB,'ast':dens.tolist(),'var':{}}; sky=4*np.pi*(180/np.pi)**2; mcA=2*np.pi*(180/np.pi)**2*(2-np.cos(np.radians(9))-np.cos(np.radians(6)))
for n,(ks,a) in cls.items():
    L=vsx(ks,a); b=abs(SkyCoord(L[:,1],L[:,2],unit='deg').galactic.b.deg); lo=b<15; fa=np.sin(np.radians(15)); o={'all':[(L[:,0]<m).sum()/(sky-mcA) for m in M],'plane':[((L[:,0]<m)&lo).sum()/sky/fa for m in M],'halo':[((L[:,0]<m)&~lo).sum()/(sky*(1-fa)-mcA) for m in M]}
    out['var'][n]={k:[float(x) for x in v] for k,v in o.items()}; print(n,len(L),'all-sky per sq deg at <12,14,16: %s | halo at 14 %.4f plane at 14 %.4f'%(np.round([o['all'][list(M).index(m)] for m in(12,14,16)],4),o['halo'][8],o['plane'][8]))
json.dump(out,open(S+'/dens/density.json','w'))
