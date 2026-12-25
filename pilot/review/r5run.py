"""Run a scoring script over the dated plates of the five tests. usage: r5run.py SCRIPT OUT [workers] [-roots DIR] [-skip plate,...] [-only plate,...] [-arg WORD]. Resumable."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,time; from concurrent.futures import ThreadPoolExecutor
a=sys.argv[1:]; opt=lambda k:a[a.index(k)+1] if k in a else ''; B=bdpaths.root(opt('-roots')) if '-roots' in a else bdpaths.DATA; O=bdpaths.root(a[1]); H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; t=time.time(); skip=opt('-skip').split(','); only=opt('-only').split(',') if '-only' in a else None
for r in('rnd','tb','nw','na','mo'):
    if not os.path.exists(f'{B}/{r}/show/win.json'): continue
    W=json.load(open(f'{B}/{r}/show/win.json')); J+=[(W[p]['jd1']-W[p]['jd0'],f'{B}/{r}',p,'%.3f'%W[p]['vl']) for p in W if os.path.exists(f'{B}/{r}/show/ref_{p}.npz') and p not in skip and (only is None or p in only)]
J.sort(reverse=True)
def go(q):
    r=os.path.basename(q[1])
    if os.path.exists(f'{O}/{r}/lt_blind/{q[2]}_rot.json'): return ''
    z=subprocess.run([sys.executable,'-W','ignore',f'{H}/{a[0]}',O,*q[1:],*([opt('-arg')] if '-arg' in a else [])],capture_output=True,text=True); return f'{r} {q[2]} FAILED '+z.stderr.strip()[-400:] if z.returncode else ''
with ThreadPoolExecutor(int(a[2]) if len(a)>2 and a[2].isdigit() else 8) as ex: bad=[x for x in ex.map(go,J) if x]
print(len(J),'plates,',len(bad),'failed,',round(time.time()-t),'s'); print('\n'.join(bad[:4]))
