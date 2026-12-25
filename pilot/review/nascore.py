"""Date and score the 30 plates of PROTOCOL-review.md, part C: the full method with blind light curves, the frozen answer rule. usage: nascore.py [run]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import beta
R=bdpaths.root('na'); OUT=bdpaths.root('rv'); H=os.path.dirname(os.path.abspath(__file__)); C3=('mirror','flip','rot'); Q=json.load(open(R+'/fresh/sample.json')); W=json.load(open(R+'/show/win.json')); D=OUT+'/na/lt_blind'
if 'run' in sys.argv:
    os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1'); os.makedirs(D,exist_ok=True)
    def go(a):
        p,c=a
        if os.path.exists(f'{D}/{p}{"_"+c if c else ""}.json'): return ''
        q=subprocess.run([sys.executable,'-W','ignore',H+'/rvcomb.py',OUT,'na',p,'%.3f'%W[p]['vl'],'lt','blind']+(['-ctl',c] if c else []),capture_output=True,text=True); return f'{p} {c} FAILED '+q.stderr.strip()[-300:] if q.returncode else ''
    P=[p for p in W if os.path.exists(f'{R}/show/ref_{p}.npz')]
    with ThreadPoolExecutor(8) as ex: list(ex.map(go,[(p,'') for p in P])); bad=[x for x in ex.map(go,[(p,'') for p in P]+[(p,c) for p in P for c in C3]) if x]
    print('\n'.join(bad))
cp=lambda k,n:(100*(beta.ppf(.025,k,n-k+1) if k else 0),100*(beta.ppf(.975,k+1,n-k) if k<n else 1)); cnt=dict(right=0,wrong=0,inconclusive=0); F={}; off=[]; ov=[]; pm=json.load(open(R+'/show/pmr.json')); nb=fb=0
for q in Q:
    p=q['plate']; f=lambda c:f'{D}/{p}{c}.json'; v='inconclusive'; s=''
    if all(os.path.exists(f(c)) for c in('',)+tuple('_'+c for c in C3)):
        d=json.load(open(f(''))); b=d['both']; nl=[x for c in C3 for x in json.load(open(f('_'+c)))['null']]; top=max(x[0] for x in nl); assert len(nl)==15; ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; v=('right' if abs(b.get('minus_log',99))<=.5 else 'wrong') if ok else v; nb+=15; fb+=sum(x[1]>=4 and x[2]>=1 and x[0]>=max(nl[j][0] for j in range(15) if j!=i) for i,x in enumerate(nl))
        s=f"stars {d['npul']}+{d['neb']} margin {b['margin']:.1f} match {b['nmatch']}/{b['npred']} minus log {b.get('minus_log',99):+.4f} d, logged night rank {b.get('rank_log',-9)}, best broken {top:.1f} peak {b['peak']:.1f}, log in window {d['log_in_window']}"
        if v=='right': off.append(round(b['minus_log']*1440,1))
    else: s='no result: '+('undated' if not pm.get(p) else 'window but no asteroid file or failed run')
    cnt[v]+=1; F.setdefault(q['field'],[]).append(v[0].upper() if v!='inconclusive' else '-'); print(f"{p:8s} {q['date'][:10]} lim {q['lim']:.1f} expected {q['nexp']:.2f} | {v:12s} | {s}"); ov.append((q['nexp'],v))
r,w=cnt['right'],cnt['wrong']; print(cnt,'right %d/30 = %.0f%% (%.0f-%.0f%%), wrong %d of %d reported (up to %.0f%%)'%(r,100*r/30,*cp(r,30),w,r+w,cp(w,r+w)[1] if r+w else 100)); print('by field',{k:''.join(v) for k,v in F.items()}); print('minutes from the log',sorted(off)); print('broken searches passing',fb,'of',nb)
for lo,hi in((0,1),(1,4),(4,99)): x=[v for n,v in ov if lo<=n<hi]; print('expected asteroids %g-%g: %d plates, right %d, wrong %d'%(lo,hi,len(x),x.count('right'),x.count('wrong')))
k=np.array([x.count('R') for x in F.values()]); rg=np.random.default_rng(1); print('field bootstrap %.0f-%.0f%%'%tuple(100*np.quantile([k[rg.integers(0,len(k),len(k))].sum()/30 for _ in range(20000)],[.025,.975]))); e=[abs(z['err']) for z in pm.values() if z]; print('dated by star motions',len(e),'median error %.2f yr'%np.median(e),'logged date in window',sum(z['log_in'] for z in pm.values() if z))
