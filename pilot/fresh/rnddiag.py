import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,csv,numpy as np
from astropy.time import Time
R=bdpaths.root(sys.argv[1]); Q={q['plate']:q for q in json.load(open(R+'/fresh/sample.json'))}; A=[]
for r in csv.DictReader(open(R+'/show/random.csv')):
    if r['result']=='no answer' and r['why']=='no star date': continue
    m=json.load(open(f"{R}/show/rm_{r['plate']}.json")); q=Q[r['plate']]
    for n,v,d,l in m.get('at_log',[]): A.append((q['lim']-v,d<12,r['plate'],n,v,d))
    print(r['plate'],r['result'],'lim',q['lim'],'vl',m['vlim'],'best night is log' if abs(m['best']-m['logged'])<.5 else '','rank of log night',next((i+1 for i,t in enumerate(m['top']) if abs(t[1]-m['logged'])<.5),None),'night',m.get('night_at_log'),[(n,v,d) for n,v,d,l in m.get('at_log',[])])
A.sort(); x=np.array([a[0] for a in A]); h=np.array([a[1] for a in A])
for a,b in((1.4,2),(2,2.5),(2.5,3),(3,4),(4,9)): g=(x>=a)&(x<b); print('limit - V in %.1f-%.1f: found %d of %d'%(a,b,h[g].sum(),g.sum()))
