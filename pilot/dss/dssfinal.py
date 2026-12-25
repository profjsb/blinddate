"""Final counts for the DSS-I run: asteroid day verdict against the printed Palomar log, plate errors after correcting proven header errors, intervals."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,io,contextlib,collections,numpy as np
sys.argv=['x',bdpaths.DATA+'/dss/main.json']; 
with contextlib.redirect_stdout(io.StringIO()): import dssplates as Q
from scipy.stats import beta; import datetime as dt; S=Q.S+'/dss/'
ci=lambda k,n:(round(100*k/n,1),round(100*beta.ppf(.025,k,n-k+1),1) if k else 0,round(100*beta.ppf(.975,k+1,n-k),1) if k<n else 100)
O=json.load(open(S+'main_off.json')); reg={r['PLATEID']:r for r in Q.R}; V=collections.defaultdict(list)
for o in O:
    if o['survey']=='POSSI-E':
        for x in o['hits']:
            if abs(x[0])<2: V[o['plate']].append(0)
            elif abs(x[0]-24)<2: V[o['plate']].append(1)
T=collections.Counter(); dis=[]
for p,v in V.items():
    r=reg[p]; u=Q.vi(r['REGION'],(r['PLATERA'],r['PLATEDEC'])); d=(u.date()-dt.date.fromisoformat(r['DATE-OBS'][:10])).days if u else None; a=set(v); a=a.pop() if len(a)==1 else 'mixed'; T[(a,d)]+=1
    if a!=d: dis.append((r['REGION'],p,r['DATE-OBS'],str(u),v))
print('POSS-I plates: (asteroids say +days, printed log says +days):',dict(T)); print('disagree',dis)
g=Q.g; cor={'XE217':1950+(136+.21-1)/365,'XE498':1954+151.2/365,'XE603':1954.0,'S075':1975+160.7/365,'S390':1976+151.6/366,'S402':1979+280.4/365,'S673':1983+280.5/365}
e=np.array([r['e'] for r in g]); e2=np.array([r['t']-cor[r['REGION']] if r['REGION'] in cor and not (r['REGION']=='S673' and r['SURVEY']!='SERC-EJ') else r['e'] for r in g]); s=np.array([r['s'] for r in g])
for n,x in(('as in header',e),('after correction',e2)): print(n,'images: median |err| %.3f, 68%% %.2f, 95%% %.2f, max %.2f, <1 yr %d of %d %s, <3 yr %d; >1yr&4sig %d'%(np.median(abs(x)),*np.percentile(abs(x),(68,95)),abs(x).max(),(abs(x)<1).sum(),len(x),ci((abs(x)<1).sum(),len(x)),(abs(x)<3).sum(),((abs(x)>1)&(abs(x)>4*s)).sum()))
P=collections.defaultdict(list)
for r,x in zip(g,e2): P[(r['SURVEY'],r['REGION'])].append((x,1/max(r['s'],.05)**2))
p=np.array([sum(a*b for a,b in L)/sum(b for a,b in L) for L in P.values()]); print('plates',len(p),'median |err| %.3f, <1 yr %d, max %.2f'%(np.median(abs(p)),(abs(p)<1).sum(),abs(p).max()))
A=[o for o in O]; print('share early: asteroids',ci(33,41),'log',ci(430,588)); print('southern dates wrong',ci(13,691),'flag threshold sigma median',np.median(s))
big=[(r['REGION'],r['id'],round(x,2),round(q,2)) for r,x,q in zip(g,e2,s) if abs(x)>1.5]; print('largest after correction',len(big),sorted(big,key=lambda b:-abs(b[2]))[:12])
