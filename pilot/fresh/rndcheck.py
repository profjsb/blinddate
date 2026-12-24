"""Check the locally integrated states against fresh JPL Horizons vectors halfway between anchor epochs (worst case). usage: rndcheck.py R plate"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,subprocess,numpy as np
from scipy.interpolate import CubicHermiteSpline
R,p=bdpaths.root(sys.argv[1]),sys.argv[2]; z=np.load(f'{R}/show/ref_{p}.npz'); T=z['T']; EP=np.array([round(2451545+(y-2000)*365.25)+.5 for y in range(1880,2000,10)]); t=T[2:-2][np.argmax(abs(T[2:-2,None]-EP).min(1))]+.7; W=[]
rg=np.random.default_rng(0); ix=rg.choice(len(z['names']),6,replace=False)
for i in ix:
    a=['curl','-s','-m','40','-G','https://ssd.jpl.nasa.gov/api/horizons.api']
    for q in ('format=text',"COMMAND='%s;'"%z['names'][i].split()[0],"OBJ_DATA='NO'","EPHEM_TYPE='VECTORS'","CENTER='500@10'","REF_PLANE='FRAME'","OUT_UNITS='AU-D'","VEC_TABLE='2'","CSV_FORMAT='YES'","TLIST='%.4f'"%t): a+=['--data-urlencode',q]
    x=np.array([float(v) for v in subprocess.run(a,capture_output=True,text=True).stdout.split('$$SOE')[1].split('$$EOE')[0].split(',')[2:5]]); y=CubicHermiteSpline(T,z['R'][:,i],z['V'][:,i])(t); W.append(np.linalg.norm(x-y)/(np.linalg.norm(x)-1)*206265)
print(p,'%.0f d from nearest anchor'%abs(t-EP).min(),'error seen from Earth at most (arcsec):',np.round(W,3))
