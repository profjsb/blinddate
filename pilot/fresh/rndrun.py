"""Run the real search and its three controls for every plate whose detections are complete. Resumable. usage: rndrun.py R [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
R=bdpaths.root(sys.argv[1]); NW=int(sys.argv[2]) if len(sys.argv)>2 else 7; Q={q['plate']:q for q in json.load(open(R+'/fresh/sample.json'))}; W=json.load(open(R+'/show/win.json')); os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; wait=[]
for p,w in W.items():
    q=Q[p]; n=round(q['w']/.33)*round(q['h']/.33); have=sum(f.endswith('.json') for f in os.listdir(f'{R}/show/{p}'))
    if have<n or not os.path.exists(f'{R}/show/ref_{p}.npz'): wait.append((p,have,n)); continue
    J+=[(p,w['vl'],c) for c in('','mirror','flip','rot') if not os.path.exists(f'{R}/show/rm_{p}{"_"+c if c else ""}.json')]
def go(a):
    p,v,c=a; r=subprocess.run([sys.executable,'-W','ignore',bdpaths.code('rndmatch.py'),R,p,'%.3f'%v]+(['-ctl',c] if c else []),capture_output=True,text=True); return (r.stdout.strip() or p+' '+c+' FAILED '+r.stderr.strip()[-300:])
t=time.time()
with ThreadPoolExecutor(NW) as ex:
    for r in ex.map(go,J): print(r,flush=True)
print('ran',len(J),'waiting for tiles',wait,round(time.time()-t),'s')
