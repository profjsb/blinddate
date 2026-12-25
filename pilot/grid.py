import bdpaths
import json,subprocess,os,sys,math
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); os.chdir(S+'/grid'); c=math.cos(math.radians(19.67))
T=[(130.1+(i-2.5)*.34/c,19.67+(j-2.5)*.34) for i in range(6) for j in range(6)]; json.dump(T,open('tiles.json','w'))
def go(a):
    p,i,(ra,de)=a; o=f't_{p}_{i}.json'
    if os.path.exists(o) and os.path.getsize(o)>300: return 1
    subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=ra,center_dec_deg=de)),'-o',o]); return os.path.exists(o) and os.path.getsize(o)>300
with ThreadPoolExecutor(6) as ex: r=list(ex.map(go,[(l.split()[0],i,t) for l in open('plates.txt') for i,t in enumerate(T)]))
print('grid tiles ok',sum(r),len(r))
