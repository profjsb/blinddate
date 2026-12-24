"""Compare DSS star-motion dates with the header dates. usage: dssshow.py OUT.json [-list]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np
from astropy.time import Time
def year(s):
    """decimal year from DATE-OBS; minutes above 59 occur in the headers and are carried over"""
    m=re.match(r'(\d{4})-(\d\d)-(\d\d)(?:T(\d+):(\d+)(?::(\d+))?)?',s or '')
    if not m: return np.nan
    y,mo,d,H,M,X=[int(v or 0) for v in m.groups()]
    try: return float(Time(f'{y}-{mo:02d}-{d:02d}').decimalyear+(H+M/60+X/3600)/24/365.25)
    except ValueError: return np.nan
if __name__=='__main__':
    R=json.load(open(bdpaths.root(sys.argv[1]))); g=[r for r in R if 't' in r]; print('images',len(R),'dated',len(g),'failed',[(r['id'],r['fail'][:40]) for r in R if 'fail' in r][:12])
    e=np.array([r['t']-year(r['DATE-OBS']) for r in g]); s=np.array([max(r['formal'],r['jack']) for r in g]); sv=np.array([r['SURVEY'] or '?' for r in g]); n=np.array([r['n'] for r in g]); rm=np.array([r['rms'] for r in g])
    for k in ['all']+sorted(set(sv.tolist())):
        q=(sv==k)|(k=='all'); x=e[q&np.isfinite(e)]; w=(e/s)[q&np.isfinite(e)]; print('%-9s n %4d median err %+.2f  median|err| %.2f  68%% %.2f 95%% %.2f  <1yr %.2f <3yr %.2f | quoted sigma %.2f, |err|/sigma 68%%: %.2f | stars %d rms %.2f'%(k,len(x),np.median(x),np.median(abs(x)),*np.percentile(abs(x),[68,95]),(abs(x)<1).mean(),(abs(x)<3).mean(),np.median(s[q]),np.percentile(abs(w),68),np.median(n[q]),np.median(rm[q])))
    if '-list' in sys.argv:
        for i in np.argsort(-abs(e/s))[:25]: r=g[i]; print(r['id'],r['SURVEY'],r['REGION'],r['PLATEID'],r['DATE-OBS'],'fit %.2f +- %.2f err %+.2f n %d of %d rms %.2f order %d start %.0f dec %.1f'%(r['t'],s[i],e[i],r['n'],r['nstar'],r['rms'],r['order'],r['start'],r['dec']))
