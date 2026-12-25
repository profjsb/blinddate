"""DASCH plate records (time, length, centre, listed site) for a run of plate numbers; resumable. usage: mflist_fetch.py out.json series first last [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,subprocess,sys,os,time
from concurrent.futures import ThreadPoolExecutor
O,ser,a,b=bdpaths.root(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); W=int(sys.argv[5]) if len(sys.argv)>5 else 8; D=json.load(open(O)) if os.path.exists(O) else {}
def go(n):
    p=f'{ser}{n:05d}'
    if p in D: return p,D[p]
    for t in range(5):
        r=subprocess.run(['curl','-s','-m','30','-w','\n%{http_code}','https://api.starglass.cfa.harvard.edu/public/plates/p/'+p],capture_output=True,text=True).stdout.rsplit('\n',1)
        try:
            if r[1]=='200':
                j=json.loads(r[0]); return p,dict(status=200,location=(j.get('location') or {}),telescope=j.get('telescope'),cls=j.get('class'),exposures=j.get('exposures'),catalog=j.get('catalog_exposures'),keys=sorted(j),njacket=len(j.get('jacket_images') or []),nmosaic=len(j.get('mosaics') or []))
            if r[1] in('404','400'): return p,dict(status=int(r[1]),body=r[0][:200])
        except Exception: pass
        time.sleep(1+2*t)
    return p,None
t0=time.time()
with ThreadPoolExecutor(W) as ex:
    for i,(p,v) in enumerate(ex.map(go,range(a,b+1))):
        if v: D[p]=v
json.dump(D,open(O,'w')); P=[f'{ser}{n:05d}' for n in range(a,b+1)]; print('asked',len(P),'have',sum(p in D for p in P),'ok',sum(D.get(p,{}).get('status')==200 for p in P),'failed',[p for p in P if p not in D][:20],'%.0f s'%(time.time()-t0))
