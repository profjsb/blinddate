"""POST-HOC variant (written after seeing the frozen result): when stars are sparse, pool the 36 tiles into 9 (3x3 of 40') or 1 (2 deg) before the same fit.
Rule uses star counts only: finest level at which the median pooled tile holds >= 25 catalogue-matched detections (else the coarsest)."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,os,csv,re,subprocess,numpy as np
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.root(sys.argv[1]); Q=json.load(open(S+'/fresh/sample.json')); src=open(bdpaths.PILOT+'/epoch_joint.py').read(); os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
os.makedirs(bdpaths.GENERATED,exist_ok=True)
for lv,h in((9,.352),(4,.52)): 
    assert src.count('<.185')==2; t=src.replace('<.185',f'<{h}').replace('ProcessPoolExecutor(6','ProcessPoolExecutor(2'); open(f'{bdpaths.GENERATED}/epoch_pool{lv}.py','w').write(t)
J=[]
for q in Q:
    f=f"{S}/fresh/{q['field']}"; T=json.load(open(f+'/bar/tiles.json'))
    if not os.path.exists(f'{f}/bar/g4.csv') or not os.path.exists(f'{f}/out.json'): continue
    R=[]
    for i in range(36):
        try: r=json.load(open(f"{f}/bar/tiles/{q['plate']}_{i}.json")); R.append(r if isinstance(r,list) else [])
        except Exception: R.append([])
    n=[sum(1 for x in csv.DictReader(r) if x['ref_number']) if r else 0 for r in R]; ra=sorted({round(t[1],4) for t in T}); 
    row={d:k for k,d in enumerate(ra)}; col={}
    for d in ra:
        for k,i in enumerate(sorted((i for i in range(36) if round(T[i][1],4)==d),key=lambda i:T[i][0])): col[i]=k
    assert len(ra)==6 and set(col.values())==set(range(6)),(q['field'],len(ra))
    if np.median(n)>=25: q['level']=36; continue
    for lv,b in((9,2),(4,3)):
        g={}
        for i in range(36): g.setdefault((row[round(T[i][1],4)]//b,col[i]//b),[]).append(i)
        m=np.median([sum(n[i] for i in v) for v in g.values()])
        if m>=25 or lv==4: break
    q['level']=lv; D=f"{S}/fresh/pool/{q['plate']}"; os.makedirs(D+'/bar/tiles',exist_ok=True); os.makedirs(D+'/web',exist_ok=True); TT=[]
    for k,v in enumerate(g.values()):
        TT.append([float(np.mean([T[i][0] for i in v])),float(np.mean([T[i][1] for i in v]))]); seen=set(); out=[]
        for i in v:
            for l in R[i][1:]:
                if l not in seen: seen.add(l); out.append(l)
        hd=next((R[i][0] for i in v if R[i]),None); json.dump(([hd]+out) if hd else [],open(f"{D}/bar/tiles/{q['plate']}_{k}.json",'w'))
    json.dump(TT,open(D+'/bar/tiles.json','w'))
    for a,b2 in((f'{f}/bar/g4.csv',D+'/bar/g4.csv'),(f'{f}/web/exps_m44.json',D+'/web/exps_m44.json')):
        if not os.path.exists(b2): os.symlink(os.path.realpath(a),b2)
    J.append((q['plate'],lv,D))
def go(a):
    p,lv,D=a; r=subprocess.run([sys.executable,'-W','ignore',f'{bdpaths.GENERATED}/epoch_pool{lv}.py',D,D+'/out.json','-modeC',p],capture_output=True,text=True,env=dict(os.environ,PYTHONPATH=bdpaths.PILOT)); return p,lv,(r.stdout+r.stderr).strip().split('\n')[0]
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(go,J): print(*r)
json.dump({q['plate']:q.get('level') for q in Q},open(S+'/fresh/pool/levels.json','w'))
