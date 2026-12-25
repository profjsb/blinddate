"""Assign DASCH plates to Barron et al. figure points. Tries several day->decimal-year conventions, minimises total mismatch."""
import bdpaths
import json,csv,sys,numpy as np,datetime as dt
from scipy.optimize import linear_sum_assignment
S=bdpaths.arg(); F=json.load(open(S+'/barron/fig6.json'))
R=[r for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['series']=='mc' and r['expdate'] and '1910'<=r['expdate'][:4]<='1975']
P={}
for r in R:
    k='mc%05d'%int(r['platenum']); e=P.setdefault(k,dict(date=r['expdate'][:10],scan=(r['scandate'] or '')[:10],nsol=0,lim=r['limMagAtlas'],cd=r['centerdist'],nexp=0)); e['nexp']+=1; e['nsol']+=r['wcssource']=='imwcs'
old={k:v for k,v in P.items() if v['scan'] and v['scan']<'2008-06'}
print('MC plates 1910-75 covering M44:',len(P),' scanned by May 2008:',len(old))
def true(d,a): 
    d=dt.date.fromisoformat(d)
    n=(d-dt.date(d.year,1,1)).days
    return {'doy':d.year+(n+.5)/365.25,'m+d/365':d.year+(d.month-1)/12+d.day/365.,'m+(d-1)/365':d.year+(d.month-1)/12+(d.day-1)/365.,'m+d/31':d.year+(d.month-1+(d.day-1)/31)/12,'m+d/30/12':d.year+(d.month-1+d.day/30)/12}[a]
px=lambda t:4618-(t-1900)*42.3
fy=np.array([px(f['true']) for f in F])
for a in('doy','m+d/365','m+(d-1)/365','m+d/31','m+d/30/12'):
    K=sorted(old); C=np.array([[min(abs(y-px(true(old[k]['date'],a))),50) for k in K] for y in fy]); i,j=linear_sum_assignment(C); c=C[i,j]
    print('%-12s matched within 0.6 px (5 d): %d/47, worst %s'%(a,(c<.6).sum(),np.round(np.sort(c)[-5:],1)))
    if a=='m+d/365': best=(i,j,K)
i,j,K=best; used=set()
for a,b in zip(i,j): 
    k=K[b]; used.add(k); d=(px(true(old[k]['date'],'m+d/365'))-fy[a]); print(F[a]['set'][:3],'%.3f'%F[a]['true'],k,old[k]['date'],'%+.2fpx'%d,'nsol',old[k]['nsol'],'lim',old[k]['lim'],'cd',old[k]['cd'])
print('unused',[(k,old[k]['date'],old[k]['nsol']) for k in K if k not in used])
print('later-scanned near figure dates',[(k,P[k]) for k in P if k not in old and any(abs(px(true(P[k]['date'],'m+d/365'))-y)<.8 for y in fy)])
