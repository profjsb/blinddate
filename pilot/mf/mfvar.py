"""Exploratory: refit the 35 deep fine-scale plates with extra terms in the per-tile design. Date error against the log for each variant."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,os,types,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA; SRC=bdpaths.PILOT+'/epoch_joint.py'
f=lambda v:float(v) if v not in('',None) else np.nan
O=[o for o in json.load(open(S+'/fresh/offaxis.json')) if o[3]>=15.5]
def root(p,fld): return next(r for r in(f'{S}/rnd/fresh/{fld}',f'{S}/fresh/{fld}') if os.path.exists(f'{r}/bar/tiles/{p}_14.json') or os.path.exists(f'{r}/bar/tiles/{p}_0.json'))
def mod(d):
    a=sys.argv; sys.argv=['x',d,'-modeC']; m=types.ModuleType('ej'); exec(compile(open(SRC).read(),SRC,'exec'),m.__dict__); sys.argv=a; return m
lev={**json.load(open(S+'/fresh/pool/levels.json')),**(json.load(open(S+'/rnd/fresh/pool/levels.json')))}
def terms(v,x,m,c):
    u=x/600; M=(m-13)/2; C=c-.9; o=np.ones(len(x)); b=[o,u,M,M**2,C,u[:,0]**2,u[:,1]**2,u[:,0]*u[:,1]]
    if 'n' in v: b=[o,u,M,M**2,C]
    if 'c' in v: b+=[C**2]
    if 'd' in v: b+=[C**2,C**3]
    if 'x' in v: b+=[C*M]
    if 'm' in v: b+=[u*M[:,None]]
    if 'k' in v: b+=[u*C[:,None]]
    if '3' in v: b+=[M**3]
    if 'u' in v: b+=[u**3,u[:,0]**2*u[:,1],u[:,0]*u[:,1]**2]
    return np.column_stack(b)
def job(a):
    p,fld,V=a; from astropy.time import Time
    m=mod(root(p,fld)); r={}; L0=m.load(p)
    e=[x for x in csv.DictReader(json.load(open(root(p,fld)+'/web/exps_m44.json'))) if x['series']+x['platenum'].zfill(5)==p][0]; y=Time(e['expdate'].rstrip('Z')).decimalyear
    for v in V:
        m.design=lambda x,mm,c,v=v:terms(v,x,mm,c)
        L=L0
        if 'F' in v: L=[(i,d,x[q],pm[q],g[q],c[q]) for i,d,x,pm,g,c in L0 for q in [g<np.quantile(g,.7)]]
        if 'B' in v: L=[(i,d,x[q],pm[q],g[q],c[q]) for i,d,x,pm,g,c in L0 for q in [g>np.quantile(g,.15)]]
        m.load=lambda _,L=L:L
        try: z=m.fit(p)
        except Exception as ex: z=None
        r[v]=(z['t']-y,1.7*max(z['formal'],z['jack']),z['n'],z['sig']) if z else None
    return p,r
if __name__=='__main__':
    V=sys.argv[1].split(','); out=sys.argv[2]
    with ProcessPoolExecutor(8) as ex: R=dict(ex.map(job,[(o[0],o[1],V) for o in O if lev.get(o[0],36)==36]))
    json.dump(R,open(f'{S}/mf/{out}.json','w')); r={o[0]:o[4] for o in O}
    P=sorted(R,key=lambda p:(p[:2]!='mf',r[p])); print(' '*9,' r ',*['%7s'%v for v in V])
    for p in P: print('%-9s %4.1f'%(p,r[p]),*['%+7.2f'%R[p][v][0] if R[p][v] else '     --' for v in V],' sig %.2f"'%R[p][V[0]][3] if R[p][V[0]] else '')
    for nm,g in(('mf',[p for p in P if p[:2]=='mf']),('other',[p for p in P if p[:2]!='mf'])):
        print('%-14s'%(nm+' med|e|'),*['%7.2f'%np.median([abs(R[p][v][0]) if R[p][v] else 99 for p in g]) for v in V]); print('%-14s'%(nm+' rms'),*['%7.2f'%np.sqrt(np.mean([R[p][v][0]**2 for p in g if R[p][v]])) for v in V]); print('%-14s'%(nm+' rms z'),*['%7.2f'%np.sqrt(np.mean([(R[p][v][0]/R[p][v][1])**2 for p in g if R[p][v]])) for v in V])
