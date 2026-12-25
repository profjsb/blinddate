"""Exposure times from trails against the log. Rule fixed after 8 trial asteroids and before the full run: use an asteroid if stars of like brightness on its image give a median false trail <10 arcsec, the fit rejects a point source by >9 in scaled chi2, and it was matched within 6 arcsec. Error per asteroid = half the 1-sigma range, combined with the median false trail as a floor. usage: trscore.py all.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np
S=bdpaths.DATA+'/'; Z=json.load(open(bdpaths.root(sys.argv[1]))); X={q['plate']:float(q['exptime']) for R in('tb','rnd') for q in json.load(open(S+R+'/fresh/sample.json'))}; SC={q['plate']:float(q['scale']) for R in('tb','rnd') for q in json.load(open(S+R+'/fresh/sample.json'))}
TRY={q['plate']+q['name'] for q in json.load(open(S+'trail/test.json'))}; pl={}; use=[]
for z in Z:
    if 't' not in z: continue
    f=float(np.median(z['ctl'])); z['false']=f; z['use']=f<10 and z['dchi_star']>9 and z['off']<6; z['exp']=X[z['plate']]; z['e']=float(np.hypot((z['thi']-z['tlo'])/2,.5*f/z['speed']*60)); z['try']=z['plate']+z['name'] in TRY
    print('%-8s %4.0f"/mm %-18s V%5.1f %3.0f"/h snr %3.0f false %4.1f dchi %4.0f off %4.1f | trail %5.1f" -> %4.0f +- %3.0f min, log %3.0f, ratio %.2f %s%s'%(z['plate'],SC[z['plate']],z['name'][:18],z['V'],z['speed'],z['snr'],f,z['dchi_star'],z['off'],z['L'],z['t'],z['e'],z['exp'],z['t']/z['exp'],'USE' if z['use'] else '',' (trial)' if z['try'] else ''))
    if z['use']: use.append(z); pl.setdefault(z['plate'],[]).append(z)
def rep(n,q):
    if not q: return
    r=np.array([z['t']/z['exp'] for z in q]); d=np.array([z['t']-z['exp'] for z in q]); g=np.array([(z['t']-z['exp'])/z['e'] for z in q]); print('%-34s n %2d ratio median %.2f, 16-84%% %.2f-%.2f | error median %+.0f min, |error| median %.0f min, within 25%%: %d | (t-log)/err rms %.1f'%(n,len(q),np.median(r),*np.percentile(r,[16,84]),np.median(d),np.median(abs(d)),(abs(r-1)<.25).sum(),np.sqrt(np.mean(g**2))))
print(); rep('all fitted',[z for z in Z if 't' in z]); rep('passing the rule',use); rep('passing, not among trials',[z for z in use if not z['try']]); rep('passing, scale < 210',[z for z in use if SC[z['plate']]<210]); rep('passing, scale > 350',[z for z in use if SC[z['plate']]>350])
P=[]
for p,q in pl.items(): w=np.array([1/z['e']**2 for z in q]); P.append(dict(plate=p,t=float(sum(w*[z['t'] for z in q])/w.sum()),e=float(w.sum()**-.5),exp=X[p],n=len(q)))
rep('plates (asteroids combined)',P); [print('   ',p['plate'],'%d asteroids %.0f +- %.0f min, log %.0f'%(p['n'],p['t'],p['e'],p['exp'])) for p in P]
from scipy.stats import spearmanr
if len(P)>4: print('rank correlation with log, plates',spearmanr([p['t'] for p in P],[p['exp'] for p in P])); print('error if every plate were guessed at the median log: |error| median %.0f'%np.median(abs(np.array([p['exp'] for p in P])-np.median([p['exp'] for p in P]))))
json.dump(dict(asteroids=Z,plates=P),open(S+'trail/score.json','w'))
