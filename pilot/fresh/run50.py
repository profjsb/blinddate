"""Run the unmodified frozen model (epoch_joint.py -modeC) on the fresh plates, field by field; also the scrambled-motion control (-null)."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,os,subprocess,sys,csv
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.root(sys.argv[1]); Q=json.load(open(S+'/fresh/sample.json')); F=sorted({q['field'] for q in Q}); os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
def ready(f):
    if os.path.exists(f'{S}/fresh/{f}/bar/g4.csv') and not os.path.exists(f'{S}/fresh/{f}/bar/part_4_0.csv.n'): return True      # from data/download.py, which has checked the counts
    L=[]
    for k in range(4):
        o=f'{S}/fresh/{f}/bar/part_4_{k}.csv'
        if not(os.path.exists(o) and os.path.exists(o+'.n')): return False
        n=open(o+'.n').read().split(); t=open(o).read().strip().split('\n')
        if len(n)!=2 or not n[1].isdigit() or len(t)-1!=int(n[1]): return False
        L+=t if k==0 else t[1:]
    open(f'{S}/fresh/{f}/bar/g4.csv','w').write('\n'.join(L)+'\n'); return True
def go(a):
    f,null=a; o=f'{S}/fresh/{f}/out{"_null" if null else ""}.json'
    if os.path.exists(o): return f,null,'have'
    r=subprocess.run([sys.executable,'-W','ignore',bdpaths.PILOT+'/epoch_joint.py',f'{S}/fresh/{f}',o,'-modeC']+(['-null'] if null else [])+[q['plate'] for q in Q if q['field']==f],capture_output=True,text=True); open(o[:-5]+'.log','w').write(r.stdout+r.stderr); return f,null,r.returncode,r.stdout.strip().split('\n')
R=[f for f in F if ready(f)]; print('ready',len(R),R)
with ThreadPoolExecutor(7) as ex:
    for r in ex.map(go,[(f,n) for n in(0,1) for f in R]):
        if not r[1] and r[2]!='have': print(r[0],r[2],*r[3],sep='\n   ')
