import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,numpy as np,collections
from astropy.time import Time
M=bdpaths.DATA+'/mfl/'; D=json.load(open(M+'a.json')); V=json.load(open(M+'shift_all.json'))
def times(p): return sorted({e['datetime'].rstrip('Z') for e in (D[p]['catalog'] or [])+(D[p]['exposures'] or []) if e.get('datetime')})
K=sorted((p for p in D if times(p)),key=lambda p:int(p[2:])); J={p:Time(times(p)).jd for p in K}
print('plates 10104-11001 with a record',sum(10104<=int(p[2:])<=11001 for p in K),'exposures',sum(len(J[p]) for p in K if 10104<=int(p[2:])<=11001))
print('gaps over 6 days between plates in number order, 9900-11060:')
q=[p for p in K if 9900<=int(p[2:])<=11060]
for a,b in zip(q,q[1:]):
    g=J[b].min()-J[a].max()
    if abs(g)>6: print('  %s -> %s  %.0f d  %s -> %s  %s -> %s'%(a,b,g,times(a)[-1][:10],times(b)[0][:10],D[a]['location']['name'],D[b]['location']['name']))
out=[(p,times(p)[0]) for a,p in zip(q,q[1:]) if J[p].min()<J[a].min()-1]; print('out of date order',len(out),out[:8])
print('dates near the end:',[(p,times(p)[0][:16]) for p in K if 10996<=int(p[2:])<=11025])
A=V['mf suspect']['all']; print('\nplates with any variable star',len(A)); 
for p,(d,n,b) in sorted(A.items(),key=lambda o:int(o[0][2:])): print(p,'%+.1f'%d,n,'%+.1f'%b,end=' ; ')
print(); print('all listed-site strings',collections.Counter(D[p]['location']['name'] for p in K))
C=(-71.55,26.4042); print('correction: %.4f sidereal h = %.4f h = %.1f min'%((C[1]-C[0])/15,(C[1]-C[0])/15/1.00273791,(C[1]-C[0])/15/1.00273791*60))
