"""After the frozen runs: test disputed southern dates. For each plate, header date against catalogue date: (1) sidereal time, (2) FIT files with either date, for dssast/dssoff36. usage: dssalt.py -> dss/alt/{h,c}_{main,confirm1}.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,copy,os,datetime as dt
from astropy.time import Time
S=bdpaths.DATA+'/dss/'; os.makedirs(S+'alt',exist_ok=True)
A={'S739':('1982-08-14','1915',55),'S742':('1982-08-12','2026',60),'S075':('1975-06-10','2050',60),'S119':('1980-10-15','0432',67),'S141':('1975-06-10','1815',60),'S186':('1975-06-14','1951',50),'S287':('1980-08-09','1823',65),'S289':('1975-06-14','2210',50),'S390':('1976-05-31','1603',50),'S402':('1979-10-08','2030',65),'S528':('1974-06-18','2010',50),'S542':('1980-10-14','0124',67),'S673':('1983-10-08','2213',60)}
def lst(t): return t.sidereal_time('mean',longitude=149.0661).hour
D={}
for d in ('main','confirm1'):
    R=[r for r in json.load(open(S+d+'.json')) if 't' in r and r['REGION'] in A and r['SURVEY'] in('SERC-J','SERC-EJ')]; H=[];C=[]
    for r in R:
        a,l,e=A[r['REGION']]; L=int(l[:2])+int(l[2:])/60; u=((L-lst(Time(a+'T00:00')))%24)*.99727+e/120; t=dt.datetime.fromisoformat(a)+dt.timedelta(hours=u); hd=Time(r['DATE-OBS']); D[r['REGION']]=(r['DATE-OBS'],a,round(((lst(hd)-e/120-L+12)%24-12)*60,1),t.isoformat()[:16],r['PLTLABEL']); H.append(r); q=copy.deepcopy(r); q['DATE-OBS']=t.isoformat()[:16]; C.append(q)
    json.dump(H,open(S+f'alt/h_{d}.json','w')); json.dump(C,open(S+f'alt/c_{d}.json','w'))
print('plate, header, catalogue date, LST at header date and time minus the logged LST (min; ~0 = header date fits, ~+-120 = a month off), catalogue mid-exposure UT')
for k,v in sorted(D.items()): print(k,*v)
