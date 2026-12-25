"""Draw the jacket test of PROTOCOL-review.md, part B: DATA/jk/draw.json, in draw order, plate names only. usage: jkpick.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,json,random
O=bdpaths.DATA+'/jk'; os.makedirs(O,exist_ok=True); E={}
for r in csv.DictReader(open(bdpaths.RESULTS+'/mf/mf1926_corrected_times.csv')): E.setdefault(r['plate'],[]).append(r['evidence'])
P=sorted(p for p,e in E.items() if any('C' in x for x in e) and not any(c in x for x in e for c in 'VEAve')); a=[p for p in P if int(p[2:])<=10992]; b=[p for p in P if int(p[2:])>=10993]; rg=random.Random(20270115); rg.shuffle(a); rg.shuffle(b)
print(len(E),'plates,',len(P),'on continuity alone:',len(a),'before the gap,',len(b),'after'); json.dump(dict(before=a[:60],after=b),open(O+'/draw.json','w')); print(' '.join(a[:35]+b[:5]))
