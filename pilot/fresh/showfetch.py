"""All DASCH detections over most of three showcase plates, plus the 36 M44 tiles used for the proper-motion date."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,subprocess,os,sys,math,time
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); P={'mc35264':None,'i30090':None,'rh05820':None}; SPAN={'mc35264':(6.2,4.8),'i30090':(8.2,10.2),'rh05820':(12.,12.)}
for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))):
    k=r['series']+r['platenum'].zfill(5)
    if k in P and r['solnum']=='0': P[k]=(float(r['ra']),float(r['dec']),r['expdate'],r['exptime'],r['limMagAtlas'])
print(P); json.dump(P,open(S+'/show/plates.json','w'))
KEEP='x_image,y_image,ra_deg,dec_deg,ref_number,magcal_magdep,mag_iso,ellipticity,theta_j2000,fwhm_pix,aflags,bflags,limiting_mag_local'.split(',')
def ok(o):
    try: return isinstance(json.load(open(o)),list)
    except Exception: return False
def go(a):
    p,ra,de,o,trim=a
    for k in range(7):
        if ok(o): return 1
        subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=ra%360,center_dec_deg=de)),'-o',o])
        if ok(o):
            if trim: json.dump([[x[c] for c in KEEP] for x in csv.DictReader(json.load(open(o)))],open(o,'w'))
            return 1
        time.sleep(1+3*k)
    return 0
J=[]; T=json.load(open(S+'/bar/tiles.json'))
for p in('i30090','rh05820'): J+=[(p,*T[i],f'{S}/bar/tiles/{p}_{i}.json',0) for i in range(36)]
for p,(ra,de,*_) in P.items():
    w,h=SPAN[p]; st=.33; nx,ny=round(w/st),round(h/st); os.makedirs(f'{S}/show/{p}',exist_ok=True)
    for j in range(ny):
        d=de+(j-(ny-1)/2)*st; c=math.cos(math.radians(d))
        J+=[(p,ra+(i-(nx-1)/2)*st/c,d,f'{S}/show/{p}/{i}_{j}.json',1) for i in range(nx)]
print(len(J),'tiles',flush=True); t=time.time(); n=g=0
with ThreadPoolExecutor(7) as ex:
    for r in ex.map(go,J):
        n+=1; g+=r
        if n%200==0: print(n,len(J),g,round(time.time()-t),flush=True)
print('done',n,g,round(time.time()-t))
