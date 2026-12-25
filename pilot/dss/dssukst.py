"""Southern plates against the UK Schmidt Telescope's own plate catalogue (ROE ukst_catalogue.lis): same field, blue J prefix (V for the Quick-V survey).
usage: dssukst.py FIT.json CATALOGUE"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,collections,datetime as dt,numpy as np
from dssshow import year
from astropy.time import Time
C=collections.defaultdict(list)
for l in open(bdpaths.root(sys.argv[2]),errors='replace'):
    l=l.rstrip('\n').ljust(64)
    try: d=dt.date(1900+int(l[30:32]) if int(l[30:32])>50 else 2000+int(l[30:32]),int(l[32:34]),int(l[34:36])); f=int(l[15:20])
    except ValueError: continue
    ls=l[36:40]; C[f].append(dict(pre=l[:2].strip(),no=l[2:7].strip(),suf=l[7].strip(),sv=l[8:11].strip(),d=d,lst=int(ls[:2])+int(ls[2:])/60 if ls.strip().isdigit() and len(ls.strip())==4 else None,exp=l[52:56].strip(),grade=l[56:61].strip(),fil=l[46:52].strip()))
P=collections.defaultdict(list)
for r in json.load(open(bdpaths.root(sys.argv[1]))):
    if r['SURVEY']!='POSSI-E' and 't' in r: P[(r['SURVEY'],r['REGION'],r['PLATEID'],r['DATE-OBS'])].append(r)
def ut(c):
    "UT of the start from the sidereal time, on the listed date"
    if c['lst'] is None: return None
    s=Time(c['d'].isoformat()+'T00:00').sidereal_time('mean',longitude=149.0661).hour; return ((c['lst']-s)%24)*.99727
n=collections.Counter(); off=[]; bad=[]; T=[]
for k,L in sorted(P.items()):
    f=int(''.join(x for x in k[1] if x.isdigit())); d=dt.date.fromisoformat(k[3][:10]); want='V' if k[0]=='SERC-QV' else 'J'
    q=[c for c in C.get(f,[]) if c['pre']==want]; w=np.array([1/max(r['formal'],r['jack'],.05)**2 for r in L]); fit=float((w*np.array([r['t'] for r in L])).sum()/w.sum()); se=float(w.sum()**-.5)
    if not q: n[k[0],'field not in catalogue']+=1; continue
    m=min(q,key=lambda c:abs((c['d']-d).days)); dd=(m['d']-d).days; n[k[0],'same date' if dd==0 else 'one day apart' if abs(dd)==1 else 'no plate on that date']+=1
    if abs(dd)>1: bad.append((k,round(fit,2),round(se,2),[(c['pre']+c['no'],c['sv'],str(c['d']),c['exp'],c['grade'],round(c['d'].year+(c['d'].timetuple().tm_yday-.5)/365.25-fit,2)) for c in q]))
    elif dd==0 and ut(m) is not None:
        h=int(k[3][11:13])+int(k[3][14:16])/60; T.append(((h-ut(m)+12)%24-12)*60-(float(m['exp'])/20 if m['exp'].isdigit() else 0))
for a in sorted(n): print(*a,n[a])
T=np.array(T); print('header time minus the catalogue mid-exposure, min: n',len(T),'median %.1f, 68%% within %.1f of it, within 5 min %d'%(np.median(T),np.percentile(abs(T-np.median(T)),68),(abs(T)<5).sum()))
print('\nno plate within a day of the header date (catalogue plates of that field: number, survey, date, exposure, grade, date minus fit in yr):')
for b in bad: print(b[0],'fit',b[1],'+-',b[2]); [print('     ',x) for x in b[3]]
