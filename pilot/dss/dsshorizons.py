"""Outside check of PROTOCOL-dss-time.md: JPL Horizons positions of ten matched asteroids at the corrected mid-exposure and at the logged one, against the detection on the image.
usage: dsshorizons.py DIR FIT.json HITS.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import time,sys,json,re,subprocess,urllib.parse,numpy as np
D,fit,hits=map(bdpaths.root,sys.argv[1:4]); sys.argv=['x',D]; import dssfit as DF; F=DF.F
from astropy.time import Time; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree
R={r['id']:r for r in json.load(open(fit)) if 't' in r}; O=[o for o in json.load(open(hits)) if o['survey']=='POSSI-E']; C=[(o['V'],o,x) for o in O for x in o['hits'] if 22<=x[0]<=26]; C.sort(key=lambda c:c[0]); C=C[:10]
def hz(name,jd):
    q=dict(format='text',COMMAND=f"'{name};'",OBJ_DATA="'NO'",EPHEM_TYPE="'OBSERVER'",CENTER="'675@399'",TLIST=f"'{jd:.6f}'",QUANTITIES="'1'",ANG_FORMAT="'DEG'",EXTRA_PREC="'YES'",CSV_FORMAT="'YES'")
    for n in range(5):
      t=subprocess.run(['curl','-s','-m','60','https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)],capture_output=True,text=True).stdout
      if '$$SOE' in t: break
      time.sleep(1+n)
    try: l=t.split('$$SOE')[1].split('$$EOE')[0].strip().split(','); return float(l[3]),float(l[4])
    except Exception: return None
def go(c):
    V,o,x=c; r=R[o['id']]; m=re.match(r'(\d{4}-\d\d-\d\d)T(\d+):(\d+)',o['date']); j0=Time(m[1]).jd+int(m[2])/24+int(m[3])/1440; n=o['ast'].split()[0]; z=np.load(f'{D}/det/{o["id"]}.npz'); s=F.Fit(D,o['id']); q=s.run(s.order(7)); nb=len(F.powers(q['order'])); pos=F.poly((np.c_[z['x'],z['y']]-s.x0)/s.h,q['order'])@q['B'][:nb]; free=cKDTree(s.at(q['t'])).query(pos)[0]>3.5; out=[]
    for j in (j0+x[0]/24,j0): p=hz(n,j); out.append(None if p is None else round(float(np.hypot(*(pos[free]-F.tan(np.array([p[0]]),np.array([p[1]]),s.r0,s.d0)[0]).T).min()),1))
    return o['plate'],o['date'],o['ast'].strip(),V,'offset h',x[0],'nearest unmatched detection, arcsec: corrected',out[0],'logged',out[1]
with ThreadPoolExecutor(1) as ex:
    for l in ex.map(go,C): print(*l)
