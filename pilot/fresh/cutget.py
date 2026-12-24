import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,sys,subprocess,base64,gzip,io,os,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
S=bdpaths.arg(); P=json.load(open(S+'/show/plates.json')); WANT={'i30090':['Carlova','Cyrene','Nuwa'],'mc35264':['Themis','Antiope','Kressmannia'],'rh05820':['Fortuna','Asterope','Penelope']}; J=[]
for p,w in WANT.items():
    m=json.load(open(f'{S}/show/match_{p}.json')); ra0,de0=np.radians(P[p][0]),np.radians(P[p][1])
    for q,(x,y) in zip(m['matches'],m['xy']):
        n=q[0].split(' ',1)[1]
        if n in w: x,y=np.radians(x/3600),np.radians(y/3600); r=np.hypot(x,y); c=np.arctan(r); de=np.arcsin(np.cos(c)*np.sin(de0)+y*np.sin(c)*np.cos(de0)/r); ra=ra0+np.arctan2(x*np.sin(c),r*np.cos(de0)*np.cos(c)-y*np.sin(de0)*np.sin(c)); J.append((p,n,float(np.degrees(ra)),float(np.degrees(de)),q[1],q[2]))
def go(a):
    p,n,ra,de,V,d=a; o=f'{S}/show/cut/{p}_{n}.fits'
    for k in range(6):
        if os.path.exists(o): return p,n,'ok'
        t=subprocess.run(['curl','-s','-m','45','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/cutout','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,center_ra_deg=ra,center_dec_deg=de))],capture_output=True,text=True).stdout
        try: b=base64.b64decode(json.loads(t)); b=gzip.decompress(b); fits.open(io.BytesIO(b)); open(o,'wb').write(b); return p,n,'ok'
        except Exception as e: err=t[:80]; time.sleep(2+3*k)
    return p,n,err
json.dump(J,open(S+'/show/cut/list.json','w'))
with ThreadPoolExecutor(2) as ex: print(*ex.map(go,J),sep='\n')
