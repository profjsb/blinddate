"""For every asteroid that crosses the plate during the blind window, take one JPL Horizons heliocentric state at mid-window and
integrate locally (sun + 8 planets) over the window; store states every 2 d while the asteroid is near the field.
usage: astrefine.py S plate R_deg Vmax"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,subprocess,json,re,os,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
S,p,Rf,Vm=bdpaths.root(sys.argv[1]),sys.argv[2],float(sys.argv[3]),float(sys.argv[4]); import astprop as A
from astropy.time import Time; from astropy.coordinates import get_body_barycentric
P=json.load(open(S+'/show/plates.json'))[p]; pm=json.load(open(S+'/show/pm.json'))[p]; s=1.7*max(pm['formal'],pm['jack']); mid=round(2451545+(pm['t']-2000)*365.25)+.5; half=3*s*365.25+4
z=np.load(f'{S}/show/ast_{p}.npz'); N=z['names']; ids=np.unique(z['R'][:,0]).astype(int); E,N2=A.elements(S,15.5); H={n:(E[i,7],E[i,8]) for i,n in enumerate(N2)}
os.makedirs(S+'/show/vec',exist_ok=True)
def vec(i):
    n=N[i].split()[0]; o=f'{S}/show/vec/{n}_{mid:.1f}.txt'
    for k in range(6):
        if os.path.exists(o) and '$$SOE' in open(o).read(): break
        a=['curl','-s','-m','40','-o',o,'-G','https://ssd.jpl.nasa.gov/api/horizons.api']
        for q in ('format=text',"COMMAND='%s;'"%n,"OBJ_DATA='NO'","EPHEM_TYPE='VECTORS'","CENTER='500@10'","REF_PLANE='FRAME'","OUT_UNITS='AU-D'","VEC_TABLE='2'","CSV_FORMAT='YES'","TLIST='%.1f'"%mid): a+=['--data-urlencode',q]
        subprocess.run(a); time.sleep(.3+k)
    try: x=[float(v) for v in open(o).read().split('$$SOE')[1].split('$$EOE')[0].split(',')[2:8]]; return i,x
    except Exception: return i,None
t0=time.time()
with ThreadPoolExecutor(4) as ex: V=list(ex.map(vec,ids))
bad=[N[i] for i,x in V if x is None]; V=[(i,x) for i,x in V if x]; print(p,'vectors',len(V),'missing',bad[:5],len(bad),round(time.time()-t0),'s; window',Time(mid-half,format='jd').iso[:10],Time(mid+half,format='jd').iso[:10])
r0=np.array([x[:3] for _,x in V]); v0=np.array([x[3:] for _,x in V]); hg=np.array([H[N[i]] for i,_ in V]); h=1.; n=int(half/h)+1; out={}
for sg in(1,-1):
    t,PL=A.planets(mid,mid+sg*n*h,sg*h); r,v=r0.copy(),v0.copy()
    for k in range(n+1):
        if k%2==0: out[t[2*k]]=(r.copy(),v.copy())
        if 2*k+2>=len(t): break
        A.steps(r,v,PL[2*k:2*k+3],A.GM,A.K2,sg*h)
T=np.array(sorted(out)); R=np.array([out[t][0] for t in T]); VV=np.array([out[t][1] for t in T])
np.savez(f'{S}/show/ref_{p}.npz',T=T,R=R,V=VV,H=hg[:,0],G=hg[:,1],names=np.array([N[i] for i,_ in V])); print('saved',R.shape)
