"""Run r4comb.py over the dated plates of the five tests. usage: r4run.py [workers] [every]. Resumable; writes DATA/rv4/."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,time; from concurrent.futures import ThreadPoolExecutor
D=bdpaths.DATA; O=D+'/rv4'; H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; t=time.time()
for r in('rnd','tb','nw','na','mo'):
    W=json.load(open(f'{D}/{r}/show/win.json')); d=f'{O}/{r}/lt_blind'; os.makedirs(d,exist_ok=True); src=f'{D}/moon/mo/lt_blind' if r=='mo' else f'{D}/rv/{r}/lt_blind'
    for p in W:
        if not os.path.exists(f'{D}/{r}/show/ref_{p}.npz'): continue
        for c in('ltp','lte'):
            if not os.path.lexists(f'{d}/{c}_{p}.npz'): os.symlink(f'{src}/{c}_{p}.npz',f'{d}/{c}_{p}.npz')
        if not os.path.exists(f'{O}/{r}/{p}.json'): J.append((W[p]['jd1']-W[p]['jd0'],r,p,'%.3f'%W[p]['vl']))
J.sort(reverse=True); J=J[::int(sys.argv[2])] if len(sys.argv)>2 else J
def go(a):
    _,r,p,v=a; q=subprocess.run([sys.executable,'-W','ignore',H+'/r4comb.py',O,r,p,v],capture_output=True,text=True); return f'{r} {p} FAILED '+q.stderr.strip()[-400:] if q.returncode else ''
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 12) as ex: bad=[x for x in ex.map(go,J) if x]
print(len(J),'plates,',len(bad),'failed,',round(time.time()-t),'s'); print('\n'.join(bad[:4]))
