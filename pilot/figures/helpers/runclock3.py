import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import json,subprocess,sys,time,os
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.DATA; ME=bdpaths.WORK; os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
J=[('.','i30090','14.0'),('.','rh05820','13.7'),('.','mc35264','15.5')]
for R in('rnd','tb','nw'):
    W=json.load(open(f'{S}/{R}/show/win.json')) if os.path.exists(f'{S}/{R}/show/win.json') else None
    for q in json.load(open(f'{S}/{R}/fresh/sample.json')):
        if W is not None and q['plate'] not in W: print(q['plate'],'has no window'); continue
        J.append((R,q['plate'],'%.3f'%(W[q['plate']]['vl'] if W else json.load(open(f"{S}/{R}/show/rm_{q['plate']}.json"))['vlim'])))
def go(a):
    if os.path.exists(f'{ME}/clock/{a[1]}.json'): return ''
    r=subprocess.run([sys.executable,'-B','-W','ignore',bdpaths.code('readclock.py'),*a],capture_output=True,text=True); return r.stdout.strip() or a[1]+' FAILED '+r.stderr[-300:]
t=time.time()
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(go,J): print(r,flush=True)
print('%.0f s'%(time.time()-t))
