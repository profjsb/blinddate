"""Run r3comb.py over the five tests. usage: r3run.py OUT exp|same [workers] [-roots DIR]. Resumable. -roots: the test folders made by r3start.py, else those of the data folder."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,time; from concurrent.futures import ThreadPoolExecutor
a=sys.argv[1:]; B=bdpaths.root(a[a.index('-roots')+1]) if '-roots' in a else bdpaths.DATA; O=bdpaths.root(a[0]); M=a[1]; H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; t=time.time()
for r in('rnd','tb','nw','na','mo'):
    if not os.path.exists(f'{B}/{r}/show/win.json'): continue
    os.makedirs(f'{O}/{r}/lt_blind',exist_ok=True); W=json.load(open(f'{B}/{r}/show/win.json')); J+=[(f'{B}/{r}',p,'%.3f'%W[p]['vl']) for p in W if os.path.exists(f'{B}/{r}/show/ref_{p}.npz')]
J.sort(key=lambda q:-json.load(open(q[0]+'/show/win.json'))[q[1]]['jd1']+json.load(open(q[0]+'/show/win.json'))[q[1]]['jd0'])      # longest windows first
def go(q):
    z=subprocess.run([sys.executable,'-W','ignore',H+'/r3comb.py',O,*q,M],capture_output=True,text=True); return f'{q[0]} {q[1]} FAILED '+z.stderr.strip()[-300:] if z.returncode else ''
with ThreadPoolExecutor(int(a[2]) if len(a)>2 and a[2].isdigit() else 10) as ex: bad=[x for x in ex.map(go,J) if x]
print(len(J),'plates,',len(bad),'failed,',round(time.time()-t),'s'); print('\n'.join(bad[:5]))
