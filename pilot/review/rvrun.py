"""Run rvcomb.py over the random tests. usage: rvrun.py OUT [workers]. Resumable: finished runs are skipped."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,time
from concurrent.futures import ThreadPoolExecutor
OUT=os.path.abspath(sys.argv[1]); NW=int(sys.argv[2]) if len(sys.argv)>2 else 10; H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
JOBS=[(r,'lt',v) for v in('blind','nn','comb-6-10','blind+nn') for r in('nw','tb','rnd')]+[('tb','tb','blind'),('tb','tb','nn'),('nw','lp','blind'),('nw','lp','nn')]
def one(r,k,v,p,vl):
    o=[]
    for c in('','mirror','flip','rot'):
        if os.path.exists(f'{OUT}/{r}/{k}_{v}/{p}{"_"+c if c else ""}.json'): continue
        q=subprocess.run([sys.executable,'-W','ignore',H+'/rvcomb.py',OUT,r,p,'%.3f'%vl,k,v]+(['-ctl',c] if c else []),capture_output=True,text=True)
        if q.returncode: o.append(f'{r} {k} {v} {p} {c} FAILED '+q.stderr.strip()[-300:])
    return o
t=time.time(); L=[]
for r,k,v in JOBS:
    W=json.load(open(bdpaths.root(r)+'/show/win.json')); L+=[(r,k,v,p,W[p]['vl']) for p in W if os.path.exists(f'{bdpaths.root(r)}/show/ref_{p}.npz')]
with ThreadPoolExecutor(NW) as ex: bad=[x for o in ex.map(lambda a:one(*a),L) for x in o]
print('\n'.join(bad)); print(len(L),'plate-variants,',len(bad),'failed,',round(time.time()-t),'s')
