"""Run mooncomb.py over the four tests, writing DATA/moon/. usage: moonrun.py [workers]. Resumable. The variable-star scores do not depend on the Moon, so those of the blind reruns in DATA/rv are linked."""
import moonlib,bdpaths,json,os,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
O=bdpaths.DATA+'/moon'; H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; t=time.time(); LAG='none,0,5,10,15,20,25'
for r in('rnd','tb','nw','na'):
    W=json.load(open(bdpaths.root(r)+'/show/win.json')); d=f'{O}/{r}/lt_blind'; os.makedirs(d,exist_ok=True)
    for p in W:
        if not os.path.exists(f'{bdpaths.root(r)}/show/ref_{p}.npz'): continue
        for c in('ltp','lte'):
            a=f'{bdpaths.DATA}/rv/{r}/lt_blind/{c}_{p}.npz'; assert os.path.exists(a),a
            if not os.path.lexists(f'{d}/{c}_{p}.npz'): os.symlink(a,f'{d}/{c}_{p}.npz')
        J+=[(r,p,'%.3f'%W[p]['vl'],c) for c in('','mirror','flip','rot') if not os.path.exists(f'{O}/{r}/moon_25/{p}{"_"+c if c else ""}.json')]
def go(a):
    r,p,v,c=a; q=subprocess.run([sys.executable,'-W','ignore',H+'/mooncomb.py',O,r,p,v,LAG]+(['-ctl',c] if c else []),capture_output=True,text=True); return f'{r} {p} {c} FAILED '+q.stderr.strip()[-400:] if q.returncode else ''
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 11) as ex: bad=[x for x in ex.map(go,J) if x]
print(len(J),'runs,',len(bad),'failed,',round(time.time()-t),'s'); print('\n'.join(bad[:5]))
