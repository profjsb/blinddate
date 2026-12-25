"""Star tiles for the fresh plates, with retries on rate limits."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,os,sys,time
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); P=json.load(open(S+'/fresh/sample.json'))
def ok(o):
    try: return isinstance(json.load(open(o)),list)
    except Exception: return False
def go(a):
    p,f,i=a; d=f'{S}/fresh/{f}/bar'; T=json.load(open(d+'/tiles.json')); o=f'{d}/tiles/{p}_{i}.json'
    for k in range(7):
        if ok(o): return 1
        subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=T[i][0],center_dec_deg=T[i][1])),'-o',o])
        if ok(o): return 1
        time.sleep(1+3*k)
    return 0
J=[(q['plate'],q['field'],i) for i in range(36) for q in P]; t=time.time(); n=g=0
with ThreadPoolExecutor(7) as ex:
    for r in ex.map(go,J):
        n+=1; g+=r
        if n%200==0: print(n,len(J),g,round(time.time()-t),flush=True)
print('done',n,g,round(time.time()-t))
