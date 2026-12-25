"""Star tiles first, then all detections over each plate (or its central 8 deg). Retries; resumable."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,subprocess,os,sys,math,time
from concurrent.futures import ThreadPoolExecutor
R=bdpaths.root(sys.argv[1]); NW=int(sys.argv[2]); Q=json.load(open(R+'/fresh/sample.json'))
KEEP='x_image,y_image,ra_deg,dec_deg,ref_number,magcal_magdep,mag_iso,ellipticity,theta_j2000,fwhm_pix,aflags,bflags,limiting_mag_local'.split(',')
def ok(o):
    try: return isinstance(json.load(open(o)),list)
    except Exception: return False
def go(a):
    p,ra,de,o,trim=a
    for k in range(7):
        if ok(o): return 1
        t=o+'.tmp'; subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=ra%360,center_dec_deg=de)),'-o',t])
        if ok(t):
            if trim: json.dump([[x[c] for c in KEEP] for x in csv.DictReader(json.load(open(t)))],open(t,'w'))
            os.replace(t,o); return 1
        time.sleep(1+3*k)
    return 0
J=[]
for q in Q:
    T=json.load(open(f"{R}/fresh/{q['field']}/bar/tiles.json")); J+=[(q['plate'],*T[i],f"{R}/fresh/{q['field']}/bar/tiles/{q['plate']}_{i}.json",0) for i in range(36)]
for q in Q:
    st=.33; nx,ny=round(q['w']/st),round(q['h']/st)
    for j in range(ny):
        d=q['dec']+(j-(ny-1)/2)*st; c=math.cos(math.radians(d)); J+=[(q['plate'],q['ra']+(i-(nx-1)/2)*st/c,d,f"{R}/show/{q['plate']}/{i}_{j}.json",1) for i in range(nx)]
print(len(J),'tiles',flush=True); t=time.time(); n=g=0
with ThreadPoolExecutor(NW) as ex:
    for r in ex.map(go,J):
        n+=1; g+=r
        if n%200==0: print(n,len(J),g,round(time.time()-t),flush=True)
print('done',n,g,round(time.time()-t))
