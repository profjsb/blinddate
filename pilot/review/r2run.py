"""Run r2comb.py over the five tests. usage: r2run.py [workers]. Resumable; writes DATA/rv2/. The variable-star scores of the blind reruns are linked."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,time; from concurrent.futures import ThreadPoolExecutor
D=bdpaths.DATA; O=D+'/rv2'; H=os.path.dirname(os.path.abspath(__file__)); os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); J=[]; t=time.time()
for r in('rnd','tb','nw','na','mo'):
    W=json.load(open(f'{D}/{r}/show/win.json')); B=json.load(open(f'{D}/{r}/show/band.json')); d=f'{O}/{r}/lt_blind'; os.makedirs(d,exist_ok=True); src=f'{D}/moon/mo/lt_blind' if r=='mo' else f'{D}/rv/{r}/lt_blind'
    for p in W:
        if not os.path.exists(f'{D}/{r}/show/ref_{p}.npz'): continue
        for c in('ltp','lte'):
            assert os.path.exists(f'{src}/{c}_{p}.npz')
            if not os.path.lexists(f'{d}/{c}_{p}.npz'): os.symlink(f'{src}/{c}_{p}.npz',f'{d}/{c}_{p}.npz')
        b=B.get(p,{}); u=not b.get('syn') or b.get('syn_err',99)>=30
        for c in('','mirror','flip','rot'):
            if (c or u) and not os.path.exists(f'{O}/{r}/r2_{p}{"_"+c if c else ""}.json'): J.append((r,p,'%.3f'%W[p]['vl'],'novar' if u else '-',c))
J.sort(key=lambda a:a[3]!='novar')
def go(a):
    r,p,v,n,c=a; q=subprocess.run([sys.executable,'-W','ignore',H+'/r2comb.py',O,r,p,v,'20',n]+(['-ctl',c] if c else []),capture_output=True,text=True); return f'{r} {p} {c} FAILED '+q.stderr.strip()[-300:] if q.returncode else ''
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 9) as ex: bad=[x for x in ex.map(go,J) if x]
print(len(J),'runs,',len(bad),'failed,',round(time.time()-t),'s'); print('\n'.join(bad[:5]))
