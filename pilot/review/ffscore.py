"""Filter test away from M44 (PROTOCOL-review.md, part A): passband.py unchanged on the 60 drawn plates, then the 3 x 3 table. Results are kept by plate and field, because one plate was drawn in two fields. usage: ffscore.py [run]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import beta
O=bdpaths.DATA+'/ff'; Q=json.load(open(O+'/sample.json')); H="import sys,json;sys.argv=['passband.py',sys.argv[1],sys.argv[2]];import bdpaths,passband;print(json.dumps(passband.job(sys.argv[2])))"
def go(q):
    r=subprocess.run([sys.executable,'-W','ignore','-c',H,f"{O}/{q['field']}",q['plate']],capture_output=True,text=True,cwd=bdpaths.PILOT,env=dict(os.environ,OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')); return json.loads(r.stdout) if r.stdout.strip() else dict(plate=q['plate'],n=0,err=r.stderr[-300:])
if 'run' in sys.argv:
    with ThreadPoolExecutor(6) as ex: json.dump([{k:v for k,v in o.items() if k!='curve'} for o in ex.map(go,Q)],open(O+'/band.json','w'),indent=0)
B={(q['plate'],q['field']):b for q,b in zip(Q,json.load(open(O+'/band.json')))}; C=('blue','yellow','red'); W=dict(blue=438.,yellow=545.,red=641.); T={c:{k:0 for k in C+('failed',)} for c in C}; F={}
for q in Q:
    b=B[q['plate'],q['field']]; bad=b.get('n',0)<40 or 'syn' not in b or b['syn_err']>30; k='failed' if bad else min(W,key=lambda c:abs(W[c]-b['syn'])); T[q['color']][k]+=1; F.setdefault(q['field'],[]).append(k==q['color'])
    print(q['plate'],q['color'],q['field'],'n',b.get('n'),'%.0f +- %.0f nm'%(b['syn'],b['syn_err']) if 'syn' in b else 'no fit','colour term',q['colorterm'],'' if k==q['color'] else '*** '+k,b.get('err',''))
print('\nlabel    '+'  '.join('%7s'%x for x in C+('failed',)))
for c in C: print('%-8s '%c+'  '.join('%7d'%T[c][k] for k in C+('failed',)),'| median %.0f nm'%np.median([B[q['plate'],q['field']]['syn'] for q in Q if q['color']==c and 'syn' in B[q['plate'],q['field']] and B[q['plate'],q['field']]['syn_err']<=30]))
r=sum(T[c][c] for c in C); n=len(Q); f=n-sum(T[c]['failed'] for c in C); g=list(F.values()); rg=np.random.default_rng(1); bs=[(lambda s:np.mean(np.concatenate(s)))([g[i] for i in rg.integers(0,len(g),len(g))]) for _ in range(10000)]
cp=lambda k,n:(100*(beta.ppf(.025,k,n-k+1) if k else 0),100*(beta.ppf(.975,k+1,n-k) if k<n else 1)); print('right %d of %d (%.0f-%.0f%%), by field %d fields (%.0f-%.0f%%); of the %d with a fit %.0f%% (%.0f-%.0f%%)'%(r,n,*cp(r,n),len(g),*100*np.quantile(bs,[.025,.975]),f,100*r/f,*cp(r,f)))
for lo,hi in((0,40),(40,100),(100,9999)):
    v=[(q['color'],B[q['plate'],q['field']]) for q in Q if lo<=B[q['plate'],q['field']].get('n',0)<hi]; a=[(c,b) for c,b in v if 'syn' in b and b['syn_err']<=30]; print('%d-%d stars: %d plates, %d with an answer, %d right; limits %s'%(lo,hi,len(v),len(a),sum(min(W,key=lambda k:abs(W[k]-b['syn']))==c for c,b in a),{c:sum(x[0]==c for x in v) for c in C}))
for c in C: print(c,'median plate limit %.1f'%np.median([q['lim'] for q in Q if q['color']==c]))
