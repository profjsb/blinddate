"""Exact plate match: PLTLABEL against the plate number in the UK Schmidt catalogue. usage: dsslabel.py FIT.json CATALOGUE"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,collections,datetime as dt,numpy as np
C={}
for l in open(bdpaths.root(sys.argv[2]),errors='replace'):
    l=l.rstrip('\n').ljust(64)
    try: d=dt.date(1900+int(l[30:32]) if int(l[30:32])>50 else 2000+int(l[30:32]),int(l[32:34]),int(l[34:36]))
    except ValueError: continue
    C[(l[:2].strip(),l[2:7].strip())]=(d,l[15:20].strip(),l[8:11].strip(),l[52:56].strip(),l[56:61].strip(),l[36:40])
P=collections.defaultdict(list)
for r in json.load(open(bdpaths.root(sys.argv[1]))):
    if r['SURVEY']!='POSSI-E' and 't' in r: P[(r['SURVEY'],r['REGION'],r['PLATEID'],r['DATE-OBS'],r['PLTLABEL'],r['PLTGRADE'],r['EXPOSURE'])].append(r)
n=collections.Counter(); G=collections.Counter()
for k,L in sorted(P.items()):
    m=re.match(r'\s*([A-Z]+)\s*(\d+)',str(k[4])); c=C.get((m[1],m[2])) if m else None; w=np.array([1/max(r['formal'],r['jack'],.05)**2 for r in L]); fit=(w*np.array([r['t'] for r in L])).sum()/w.sum()
    if not c: n['label not in catalogue']+=1; print('no entry',k); continue
    dd=(c[0]-dt.date.fromisoformat(k[3][:10])).days; fs=''.join(x for x in k[1] if x.isdigit()).lstrip('0')==c[1].lstrip('0'); g=re.search(r'\d+$',c[4]); gs=g is not None and g[0]==str(k[5]).strip(); es=c[3].isdigit() and abs(int(c[3])/10-k[6])<1.5
    n['same date' if dd==0 else 'other date']+=1; G[('grade same' if gs else 'grade differs','exposure same' if es else 'exposure differs')]+=1
    if dd or not fs or not(gs or es): print(k,'n',len(L),'fit %.2f +- %.2f'%(fit,w.sum()**-.5),'| catalogue',str(c[0]),'field',c[1],'survey',c[2],'exp',c[3],'grade',c[4],'LST',c[5],'| catalogue minus header',dd,'d')
print(dict(n),dict(G))
