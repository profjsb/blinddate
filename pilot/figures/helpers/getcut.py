"""The same three patches of sky on other plates of the field (public DASCH cutout service, the one the project already uses)."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import json,subprocess,base64,gzip,io,os,time
from astropy.io import fits
O=bdpaths.WORK+'/cut2/'; L=[q for q in json.load(open(bdpaths.DATA+'/show/cut/list.json')) if q[0]=='mc35264']
for p in('mc36280','mc36225'):
    for q in L:
        o=f'{O}{p}_{q[1]}.fits'; e=''
        for k in range(4):
            if os.path.exists(o): break
            t=subprocess.run(['curl','-s','-m','45','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,center_ra_deg=q[2],center_dec_deg=q[3]))],capture_output=True,text=True).stdout
            try: b=gzip.decompress(base64.b64decode(json.loads(t))); fits.open(io.BytesIO(b)); open(o,'wb').write(b)
            except Exception: e=t[:90]; time.sleep(2)
        print(p,q[1],'ok' if os.path.exists(o) else 'no: '+e)
