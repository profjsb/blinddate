import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,json,datetime as dt,collections
S=bdpaths.DATA+'/dss/'; L=list(csv.DictReader(open(S+'ext/mast_plates.csv'))); print('rows',len(L)); K={(r['plateLabel'].replace(' ',''),r['Survey'],r['Region']):r for r in L}; seen=set(); out=[]
def yr(s): d=dt.date.fromisoformat(s[:10]); return d.year+(d.timetuple().tm_yday-.5)/365.25
for r in json.load(open(S+'main.json')):
    k=(r['PLTLABEL'].replace(' ',''),r['SURVEY'],r['REGION'])
    if k in seen: continue
    seen.add(k); m=K.get(k)
    if not m or not m['Epoch']: out.append((k,'no entry')); continue
    if abs(float(m['Epoch'])-yr(m['UTobservation']))>.05: out.append((r['SURVEY'],r['REGION'],r['PLATEID'],r['DATE-OBS'],'MAST epoch',m['Epoch'],'MAST UT',m['UTobservation']))
print('plates in the random sample',len(seen),'| MAST epoch and date disagree by more than 0.05 yr, or missing:',len(out)); [print(*o) for o in out]
n=0
for m in L:
    try: n+=abs(float(m['Epoch'])-yr(m['UTobservation']))>.5
    except Exception: pass
print('whole MAST list: epoch and date more than half a year apart:',n)
