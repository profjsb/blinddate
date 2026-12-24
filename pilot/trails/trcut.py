import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,glob,subprocess,base64,gzip,io,os,time
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
S=bdpaths.DATA+'/trail/'; J=[o for f in sorted(glob.glob(S+'pos/*.json')) for o in json.load(open(f))]
def go(q):
    o=f"{S}cut/{q['plate']}_{q['name'].split()[0]}.fits"; err=''
    for k in range(5):
        if os.path.exists(o): return 'ok'
        t=subprocess.run(['curl','-s','-m','45','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout','-H','content-type: application/json','-d',json.dumps(dict(plate_id=q['plate'],solution_number=0,center_ra_deg=q['ra'],center_dec_deg=q['dec']))],capture_output=True,text=True).stdout
        try: b=gzip.decompress(base64.b64decode(json.loads(t))); fits.open(io.BytesIO(b)); open(o,'wb').write(b); return 'ok'
        except Exception: err=t[:80]; time.sleep(1+2*k)
    return q['plate']+' '+err
t0=time.time()
with ThreadPoolExecutor(6) as ex: Z=list(ex.map(go,J))
print(len(J),Z.count('ok'),[z for z in Z if z!='ok'],'%.0f s'%(time.time()-t0))
