"""Run ebcomb.py for every plate with a window: the real search first (it stores the variable score), then its three controls. Resumable. usage: ebrun.py R [workers] [-noctl]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
R=bdpaths.root(sys.argv[1]); NW=int(sys.argv[2]) if len(sys.argv)>2 else 6; W=json.load(open(R+'/show/win.json')); os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def one(p,c):
    if os.path.exists(f'{R}/show/lt_{p}{"_"+c if c else ""}.json'): return ''
    r=subprocess.run([sys.executable,'-W','ignore',bdpaths.code('ltcomb.py'),R,p,'%.3f'%W[p]['vl']]+(['-ctl',c] if c else []),capture_output=True,text=True); return r.stdout.strip() or p+' '+c+' FAILED '+r.stderr.strip()[-400:]
def go(p):
    o=[one(p,'')]
    if '-noctl' not in sys.argv: o+=[one(p,c) for c in('mirror','flip','rot')]
    return '\n'.join(x for x in o if x)
t=time.time(); L=sorted((p for p in W if os.path.exists(f'{R}/show/ref_{p}.npz')),key=lambda p:-(W[p]['jd1']-W[p]['jd0']))
with ThreadPoolExecutor(NW) as ex:
    for r in ex.map(go,L):
        if r: print(r,flush=True)
print('plates',len(L),'of',len(W),round(time.time()-t),'s')
