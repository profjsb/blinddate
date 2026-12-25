"""Star-motion windows from the WCS refit: date +-3 x 1.7 x max(formal, jackknife), cut to 1880-1995. The logged date is used only in the printout. usage: tbwin.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,math,numpy as np
from concurrent.futures import ProcessPoolExecutor
from astropy.time import Time
R=bdpaths.root(sys.argv[1]); import wcsfit as F
def job(q):
    try: s,z,_=F.date(f"{R}/fresh/{q['field']}",q['plate'])
    except np.linalg.LinAlgError: z=None
    return z and dict(t=float(z['t']),sig=1.7*float(max(z['formal'],z['jack'])),n=int(z['n']),order=int(z['order']))
if __name__=='__main__':
    Q=json.load(open(R+'/fresh/sample.json')); W={}; pm={}; JD=lambda y:2451545+(y-2000)*365.25
    with ProcessPoolExecutor(8) as ex: Z=list(ex.map(job,Q))
    for q,z in zip(Q,Z):
        p=q['plate']; y=Time(q['date']).decimalyear
        if not z: pm[p]=None; print(p,'NO DATE'); continue
        a,b=max(1880.,z['t']-3*z['sig']),min(1995.,z['t']+3*z['sig']); z.update(win=[a,b],err=z['t']-y,log_in=bool(a<=y<=b)); pm[p]=z
        print(p,'%.2f +- %.2f minus log %+.2f window %.1f-%.1f n %d order %d'%(z['t'],z['sig'],z['err'],a,b,z['n'],z['order']),'' if z['log_in'] else 'LOGGED DATE OUTSIDE'); 
        if b-a>.05: W[p]=dict(ra=q['ra'],dec=q['dec'],rad=math.hypot(q['w'],q['h'])/2+1.6,vl=min(q['lim']-1.9,15.5),jd0=JD(a),jd1=JD(b))
    json.dump(W,open(R+'/show/win.json','w')); json.dump(pm,open(R+'/show/pmr.json','w')); e=np.array([abs(z['err']) for z in pm.values() if z]); print('windows',len(W),'median |error| %.2f yr'%np.median(e),'years to search %.0f'%sum((w['jd1']-w['jd0'])/365.25 for w in W.values()))
