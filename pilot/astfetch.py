import bdpaths
import json,csv,subprocess,os,sys,math
from concurrent.futures import ThreadPoolExecutor
os.chdir(bdpaths.root(sys.argv[1] if len(sys.argv)>1 else 'web')); B='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot'
J=[('i30090','Carlova',130.66933,19.19856),('i30090','Cyrene',128.39571,20.15239),('rh05820','Melpomene',122.93408,17.20517),('rh05820','Fortuna',122.27217,18.02847),('rh05820','Penelope',127.38563,16.57294),('rh05820','Eos',123.38475,18.01164),('rh05820','Budrosa',123.38354,15.98589)]
def go(j):
    p,n,ra,de=j; o=f'ast_{p}_{n}.json'
    if not(os.path.exists(o) and os.path.getsize(o)>300):
        subprocess.run(['curl','-s','-m','60','-X','POST',B,'-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=ra,center_dec_deg=de)),'-o',o])
    r=json.load(open(o)); 
    if not isinstance(r,list): return p,n,str(r)[:100]
    r=list(csv.DictReader(r)); L=[]
    for x in r:
        if not x['ra_deg']: continue
        dx=(float(x['ra_deg'])-ra)*math.cos(math.radians(de))*3600; dy=(float(x['dec_deg'])-de)*3600
        L.append((round(math.hypot(dx,dy),1),round(dx,1),round(dy,1),'cat' if x['ref_number'] else 'UNCAT',x['magcal_magdep'][:5]))
    L.sort(); return p,n,len(r),'uncat',sum(a[3]=='UNCAT' for a in L),L[:4]
with ThreadPoolExecutor(4) as ex:
    for r in ex.map(go,J): print(r)
