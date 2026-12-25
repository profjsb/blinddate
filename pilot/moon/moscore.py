"""Date and score the 30 plates of PROTOCOL-moon.md, without and with the Moon score in one pass. usage: moscore.py [run]"""
import moonlib,bdpaths,sys,os,json,subprocess,numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import beta
R=bdpaths.root('mo'); O=bdpaths.DATA+'/moon'; H=os.path.dirname(os.path.abspath(__file__)); C3=('mirror','flip','rot'); LAG=('none','0','5','10','15','20','25'); Q=json.load(open(R+'/fresh/sample.json')); W=json.load(open(R+'/show/win.json')); f=lambda l,p,c='':f'{O}/mo/moon_{l}/{p}{"_"+c if c else ""}.json'
if 'run' in sys.argv:
    os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
    def go(a):
        p,c=a
        if os.path.exists(f('25',p,c)): return ''
        q=subprocess.run([sys.executable,'-W','ignore',H+'/mooncomb.py',O,'mo',p,'%.3f'%W[p]['vl'],','.join(LAG)]+(['-ctl',c] if c else []),capture_output=True,text=True); return f'{p} {c} FAILED '+q.stderr.strip()[-300:] if q.returncode else ''
    P=[p for p in W if os.path.exists(f'{R}/show/ref_{p}.npz')]
    with ThreadPoolExecutor(10) as ex: bad=[x for x in ex.map(go,[(p,'') for p in P]) if x]; bad+=[x for x in ex.map(go,[(p,c) for p in P for c in C3]) if x]
    print('\n'.join(bad) or 'all runs finished')
cp=lambda k,n:(100*(beta.ppf(.025,k,n-k+1) if k else 0),100*(beta.ppf(.975,k+1,n-k) if k<n else 1)); X={}
for l in LAG:
    for q in Q:
        p=q['plate']
        if not all(os.path.exists(f(l,p,c)) for c in('',)+C3): X[l,p]=dict(v='inconclusive',m=None,first=False,fp=0,s='no result'); continue
        d=json.load(open(f(l,p))); b=d['both']; nl=[x for c in C3 for x in json.load(open(f(l,p,c)))['null']]; top=max(x[0] for x in nl); ok=b['margin']>=4 and b['nmatch']>=1 and b['peak']>=top; hit=abs(b.get('minus_log',99))<=.5; k=b.get('rank_log',-9)
        X[l,p]=dict(v=('right' if hit else 'wrong') if ok else 'inconclusive',m=b['margin'],first=k==0,fp=sum(x[1]>=4 and x[2]>=1 and x[0]>=max(nl[j][0] for j in range(15) if j!=i) for i,x in enumerate(nl)),mt=d['moon_top'],ml=max(d['moon_at_log'],default=None),s=f"lead {b['margin']:5.1f} match {b['nmatch']}/{b['npred']} minus log {b.get('minus_log',99):+.4f} d, true night rank {k}, peak {b['peak']:.1f} best broken {top:.1f}, stars {d['npul']}+{d['neb']}",off=b.get('minus_log',99)*1440)
for q in Q:
    p=q['plate']; a,b=X['none',p],X['0',p]; print(f"{p:8s} {q['date'][:10]} lim {q['lim']:.1f} | without: {a['v']:12s} {a['s']}"); print(f"{'':28s} | with:    {b['v']:12s} {b['s']} | Moon score at the log {b.get('ml')}, at the leading dates {b.get('mt',[])[:4]}"+('   <<< CHANGED' if a['v']!=b['v'] else ''))
for l in LAG:
    r,w=(sum(X[l,q['plate']]['v']==v for q in Q) for v in('right','wrong')); c=[(q['plate'],X['none',q['plate']]['v']+' -> '+X[l,q['plate']]['v']) for q in Q if X[l,q['plate']]['v']!=X['none',q['plate']]['v']]
    print(f"{dict(none='no Moon score').get(l,'REAL MOON' if l=='0' else 'Moon moved '+l+' d'):16s} right {r} wrong {w} inconclusive {30-r-w} | {100*r/30:.0f}% ({cp(r,30)[0]:.0f}-{cp(r,30)[1]:.0f}%) wrong up to {cp(w,r+w)[1] if r+w else 100:.0f}% of reports | true night first {sum(X[l,q['plate']]['first'] for q in Q)} | broken searches passing {sum(X[l,q['plate']]['fp'] for q in Q)} | changes {c}")
