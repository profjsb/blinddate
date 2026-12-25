"""Save matched residuals (at the logged epoch, frozen design) with detection properties, for every deep fine-scale plate."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,numpy as np
from concurrent.futures import ProcessPoolExecutor
from mfvar import *
def job(a):
    p,fld=a; from astropy.time import Time
    m=mod(root(p,fld)); L=m.load(p); d=root(p,fld); e=[x for x in csv.DictReader(json.load(open(d+'/web/exps_m44.json'))) if x['series']+x['platenum'].zfill(5)==p][0]; y=Time(e['expdate'].rstrip('Z')).decimalyear; T=m.T; out=[]
    ra0,de0=float(e['ra']),float(e['dec'])
    for l in L:
        i=l[0]; r=[x for x in csv.DictReader(json.load(open(f'{d}/bar/tiles/{p}_{i}.json')))]; r=[x for x in r if all(np.isfinite(f(x[k])) for k in('ra_deg','dec_deg','x_image','y_image'))]; assert len(r)==len(l[1])
        B=None
        for rad in(12,6,4,3.5,3.5,3.5):
            q,j,X,cat=m.tile(y,l,B,rad)
            if len(q)<14: break
            Y=l[1][j[q]]-cat[q]; w=np.ones(len(q))
            for _ in range(6): B=np.linalg.lstsq(X[q]*w[:,None],Y*w[:,None],rcond=None)[0]; R=Y-X[q]@B; s=np.median(np.hypot(*R.T))/1.177+.03; w=1/np.sqrt(1+(R**2).sum(1)/s**2/4)
        if len(q)<14: continue
        XX=l[2][q]; ra,de=T[i]; xi=(ra-ra0+180)%360-180; X0=np.array([xi*np.cos(np.radians(de)),de-de0])   # tile centre from plate centre, deg
        for k in range(len(q)):
            D=r[j[q[k]]]; out.append([i,*XX[k],*l[3][q[k]],l[4][q[k]],l[5][q[k]],*R[k],w[k],s,*X0,*[f(D[z]) for z in('x_image','y_image','ellipticity','theta_j2000','fwhm_pix','iso_area_sqdeg','flux_max_adu','background','plate_center_dist_deg','bflags','blended_mag','aflags')]])
    np.save(f'{S}/mf/res_{p}.npy',np.array(out)); return p,len(out),y
if __name__=='__main__':
    with ProcessPoolExecutor(8) as ex: R=list(ex.map(job,[(o[0],o[1]) for o in O if lev.get(o[0],36)==36]))
    json.dump({p:y for p,n,y in R},open(S+'/mf/years.json','w')); print(R)
