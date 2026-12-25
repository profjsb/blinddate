"""Star-motion windows for the random sample: +-3 x 1.7 x max(formal, jackknife), cut to 1880-1995. Never reads the logged date except for the printout."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,sys,math
from astropy.time import Time
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json')); L=json.load(open(R+'/fresh/pool/levels.json')); W={}; pm={}; JD=lambda y:2451545+(y-2000)*365.25; n=0
for q in Q:
    p=q['plate']; f=f"{R}/fresh/{q['field']}/out.json" if L[p]==36 else f'{R}/fresh/pool/{p}/out.json'; o=(json.load(open(f)) if os.path.exists(f) else {}).get(p); y=Time(q['date']).decimalyear
    if not o: print(p,'level',L[p],'NO DATE'); pm[p]=None; continue
    s=1.7*max(o['formal'],o['jack']); a,b=max(1880.,o['t']-3*s),min(1995.,o['t']+3*s); pm[p]=dict(t=o['t'],sig=s,level=L[p],err=o['t']-y,win=[a,b],log_in=bool(a<=y<=b))
    print(p,'level',L[p],'%.2f +- %.2f  minus log %+.2f  window %.1f-%.1f'%(o['t'],s,o['t']-y,a,b),'' if a<=y<=b else 'LOGGED DATE OUTSIDE')
    if b-a<.05: print('   empty window'); continue
    W[p]=dict(ra=q['ra'],dec=q['dec'],rad=math.hypot(q['w'],q['h'])/2+1.6,vl=min(q['lim']-1.9,15.5),jd0=JD(a),jd1=JD(b))
json.dump(W,open(R+'/show/win.json','w')); json.dump(pm,open(R+'/show/pmr.json','w')); print('windows',len(W),'of',len(Q),'total years',round(sum((w['jd1']-w['jd0'])/365.25 for w in W.values())))
