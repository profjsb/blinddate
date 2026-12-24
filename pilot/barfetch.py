"""Fetch 20' DASCH star tiles for the Barron plates (36-tile, 2 deg grid) and for the filter-test plates (inner 9 tiles)."""
import bdpaths
import json,subprocess,os,sys,math,time,glob,shutil
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); D=S+'/bar/tiles'; os.makedirs(D,exist_ok=True); c=math.cos(math.radians(19.67))
T=[(130.1+(i-2.5)*.34/c,19.67+(j-2.5)*.34) for i in range(6) for j in range(6)]; json.dump(T,open(S+'/bar/tiles.json','w'))
order=sorted(range(36),key=lambda k:max(abs(k//6-2.5),abs(k%6-2.5)))   # 4 centre tiles, then 12, then 20
B='mc00342 mc00347 mc00350 mc00355 mc00380 mc00896 mc02923 mc02979 mc04839 mc05077 mc05161 mc05176 mc08121 mc08175 mc12668 mc12669 mc15504 mc16427 mc17343 mc21435 mc21436 mc21438 mc21439 mc21440 mc21474 mc21475 mc35034 mc35231 mc35252 mc35264 mc35274 mc35279 mc35294 mc35307 mc35326 mc36225 mc36235 mc36280 mc36306 mc38526 mc38527 mc38529 mc38531 mc38532 mc39048 mc39053 mc39237'.split()
Fp=json.load(open(S+'/bar/filt.json')) if os.path.exists(S+'/bar/filt.json') else []
def ok(o):
    try: return isinstance(json.load(open(o)),list)
    except Exception: return False
def go(a):
    p,i=a; p,_,s=p.partition(':'); o=f'{D}/{p}_{i}.json'
    if ok(o): return 1
    g=f'{S}/grid/t_{p}_{i}.json'
    if ok(g): shutil.copy(g,o); return 1
    for k in range(6):
        subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=int(s or 0),refcat='atlas',center_ra_deg=T[i][0],center_dec_deg=T[i][1])),'-o',o])
        if ok(o): return 1
        time.sleep(2+3*k)
    return 0
jobs=[(p,i) for i in order[:16] for p in B]+[(p,i) for i in order[:16] for p in Fp]+[(p,i) for i in order[16:] for p in B]
t=time.time(); n=0; good=0
with ThreadPoolExecutor(7) as ex:
    for r in ex.map(go,jobs):
        n+=1; good+=r
        if n%100==0: print(n,len(jobs),good,round(time.time()-t),flush=True)
print('done',n,good,round(time.time()-t))
