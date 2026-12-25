"""Stage 1 by plate, and candidate header errors (PROTOCOL-dss.md): flagged = more than 1 yr and 4 sigma from DATE-OBS. Outside record for POSS-I: VizieR VI/25 (local start time, PST = UT-8 h).
usage: dssplates.py FIT.json [FIT2.json ...] [-ids: list single-image flags to confirm]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,collections,datetime as dt,numpy as np
from dssshow import year
S=bdpaths.DATA; R=[r for f in sys.argv[1:] if f[0]!='-' for r in json.load(open(bdpaths.root(f)))]
V={}; BADPOS=[]
for l in open(S+'/dss/ext/vi25.tsv'):
    x=[v.strip() for v in l.rstrip('\n').split('\t')]
    if len(x)>16 and x[0].isdigit() and x[2].isdigit(): V[int(x[2])]=(x[8],x[10],x[1],float(x[4])if 0 else None,x[22],x[23])
from astropy.coordinates import SkyCoord
def vi(reg,rd=None):
    """start of the red exposure in UT from the printed log"""
    if not reg.startswith('XE') or not reg[2:].isdigit() or int(reg[2:])+1 not in V: return None
    d,t,_,_,ra,de=V[int(reg[2:])+1]       # the catalog's running number is one above the DSS name; checked by position below
    if rd is not None and SkyCoord(ra+' '+de,unit=('hourangle','deg')).separation(SkyCoord(*rd,unit='deg')).deg>1.5: BADPOS.append((reg,rd,ra,de)); return None
    try: a=dt.datetime.strptime(d,'%Y-%m-%d'); h,m=map(int,t.split(':'))
    except ValueError: return None
    return a+dt.timedelta(hours=h+8+(24 if h<12 else 0),minutes=m)       # the printed date is that of the evening
g=[r for r in R if 't' in r and np.isfinite(year(r['DATE-OBS']))]; P=collections.defaultdict(list)
for r in g: r['e']=r['t']-year(r['DATE-OBS']); r['s']=max(r['formal'],r['jack']); r['flag']=abs(r['e'])>1 and abs(r['e'])>4*r['s']; P[(r['SURVEY'],r['REGION'],r['PLATEID'],r['DATE-OBS'])].append(r)
print('images',len(R),'dated',sum('t' in r for r in R),'with header date',len(g),'plates',len(P),'flagged images',sum(r['flag'] for r in g))
def comb(L): w=np.array([1/max(r['s'],.05)**2 for r in L]); e=np.array([r['e'] for r in L]); return float((w*e).sum()/w.sum()),float(max(w.sum()**-.5,np.std(e)/max(len(e)-1,1)**.5 if len(e)>1 else 0)),float(e.max()-e.min())
for s in ['all']+sorted({k[0] for k in P}):
    q=[comb(L) for k,L in P.items() if s in('all',k[0])]; e=np.abs([x[0] for x in q]); print('%-9s plates %4d  median |error| %.2f yr  <1 yr %.3f  <3 yr %.3f'%(s,len(q),np.median(e),(e<1).mean(),(e<3).mean()))
print('\nplates with a flagged image:')
for k,L in sorted(P.items(),key=lambda x:-abs(comb(x[1])[0])):
    f=sum(r['flag'] for r in L)
    if not f: continue
    e,se,sp=comb(L); ok=f>=2 and all(abs(r['e']-e)<3*r['s'] for r in L); u=vi(k[1],(L[0]['PLATERA'],L[0]['PLATEDEC'])); print(' ',*k,'images',len(L),'flagged',f,'fit %.2f +- %.2f header %.2f err %+.2f'%(year(k[3])+e,se,year(k[3]),e),'CANDIDATE' if ok else 'needs another image' if len(L)==1 else 'images disagree','| printed log (UT)',u,[r['id'] for r in L if r['flag']])
D=collections.Counter(); N=0; odd=[]
for k in P:
    u=vi(k[1],(P[k][0]['PLATERA'],P[k][0]['PLATEDEC']))
    if u is None or k[0]!='POSSI-E': continue
    N+=1; d=(u.date()-dt.date.fromisoformat(k[3][:10])).days; D[d if abs(d)<=1 else 'other']+=1
    if abs(d)>1: odd.append((k[1],k[3],str(u)))
print('\nPOSS-I plates with a printed log:',N,'| printed UT date minus header date, days:',dict(D)); print('more than a day apart:',odd); print('position does not match the log entry:',len(BADPOS),BADPOS[:4])
T=[]
for k in P:
    u=vi(k[1],(P[k][0]['PLATERA'],P[k][0]['PLATEDEC'])) if k[0]=='POSSI-E' else None
    if u: h,m=k[3][11:16].split(':'); w=lambda x:(x-u.hour*60-u.minute+720)%1440-720; T.append((w(int(h)*60+int(m)),w(int(h)*60+.6*int(m))))
T=np.array(T); print('header time minus printed start, min: read hh:mm median abs %.1f, read hh.hh median abs %.1f; within 1 min %d and %d of %d'%(*np.median(abs(T),0),*(abs(T)<=1.01).sum(0),len(T)))
json.dump([[*k,*comb(L),len(L),sum(r['flag'] for r in L)] for k,L in P.items()],open(S+'/dss/plates.json','w'))
