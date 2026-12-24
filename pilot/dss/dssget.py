"""Random DSS-I images: 30' FITS cutout from STScI, source detection, Gaia DR3 stars (VizieR). Resumable; keeps detections and headers, and the pixels only within 15 deg of the ecliptic.
usage: dssget.py DIR SEED N [workers]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,json,subprocess,time,threading,numpy as np
from concurrent.futures import ThreadPoolExecutor
D,SEED,N=bdpaths.root(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); NW=int(sys.argv[4]) if len(sys.argv)>4 else 4; SZ=30.
for d in('img','det','gaia'): os.makedirs(f'{D}/{d}',exist_ok=True)
rg=np.random.default_rng(SEED); ra=360*rg.random(N); de=np.degrees(np.arcsin(2*rg.random(N)-1)); P=[(f'{SEED%1000:03d}{i:04d}',round(float(a),4),round(float(b),4)) for i,(a,b) in enumerate(zip(ra,de))]
json.dump(P,open(D+'/positions.json','w'))
def curl(o,args,to): return subprocess.run(['curl','-s','-L','-m',str(to),'-o',o]+args).returncode
def image(q):
    """first-generation survey: POSS-I E north of the equator, SERC-J south of it"""
    k,a,b=q; o=f'{D}/img/{k}.fits'
    for n in range(4):
        if os.path.exists(o) and open(o,'rb').read(6)==b'SIMPLE': return o
        curl(o,['-G','https://archive.stsci.edu/cgi-bin/dss_search','-d',f"v={'poss1_red' if b>=0 else 'phase2_gsc1'}",'-d',f'r={a}','-d',f'd={b}','-d',f'e=J2000&h={SZ:.0f}&w={SZ:.0f}&f=fits&c=none&fov=NONE&v3='],90); time.sleep(.5+2*n)
    return o if os.path.exists(o) and open(o,'rb').read(6)==b'SIMPLE' else None
def lim(a,b):
    """star limit by Galactic latitude, to keep the list near the number a cutout needs"""
    from astropy.coordinates import SkyCoord
    g=abs(SkyCoord(a,b,unit='deg').galactic.b.deg); return 16. if g<8 else 17. if g<20 else 18. if g<35 else 18.5
def gaia(q):
    k,a,b=q; mx=lim(a,b); o=f'{D}/gaia/{k}.tsv'
    for n in range(5):
        if os.path.exists(o): return sum(l.lstrip()[:1].isdigit() for l in open(o))
        if curl(o+'.part',['-G','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','--data-urlencode','-source=I/355/gaiadr3','--data-urlencode',f'-c={a} {b:+}','-d',f'-c.bm={SZ+3:.0f}','--data-urlencode','-out=Source,RA_ICRS,DE_ICRS,pmRA,pmDE,RUWE,Gmag,BP-RP','--data-urlencode',f'Gmag=<{mx}','-d','-out.max=60000'],100)==0:
            t=open(o+'.part',errors='ignore').read()
            if '\nSource\t' in t and t.endswith('\n\n') and t.count('\n')<60000: os.replace(o+'.part',o); continue
        time.sleep(.5+2*n)
    return sum(l.lstrip()[:1].isdigit() for l in open(o)) if os.path.exists(o) else -1
def detect(k,o):
    import sep; from astropy.io import fits; from astropy.wcs import WCS
    out=f'{D}/det/{k}.npz'
    if os.path.exists(out): return 0
    h=fits.open(o)[0]; im=h.data.astype('f4').copy(order='C'); H=h.header; bg=sep.Background(im,bw=64,bh=64); im=im-bg.back(); sep.set_extract_pixstack(3000000); sep.set_sub_object_limit(8192)
    s=sep.extract(im,1.8,err=bg.globalrms,minarea=6,deblend_cont=.005); x,y=s['x'],s['y']; r,_=sep.flux_radius(im,x,y,6.*s['a'],.5,normflux=s['flux'],subpix=5); xw,yw,_=sep.winpos(im,x,y,np.clip(2/2.35*r,.8,6)); bad=~(np.hypot(xw-x,yw-y)<1.5); xw[bad],yw[bad]=x[bad],y[bad]
    f,_,_=sep.sum_circle(im,x,y,4.); w=WCS(H); r0,d0=w.all_pix2world(xw,yw,0)
    np.savez_compressed(out,x=xw,y=yw,xi=x,yi=y,ra=r0,dec=d0,f=f,ft=s['flux'],peak=s['peak'],a=s['a'],b=s['b'],th=s['theta'],r=r,fl=s['flag'],npix=s['npix'],rms=bg.globalrms,hdr=json.dumps({c:(v if isinstance(v,(int,float,str,bool)) else str(v)) for c,v in H.items() if c not in('','COMMENT','HISTORY')})); return len(x)
L=threading.Semaphore(8); T0=time.time(); C=dict(n=0,bad=0)
def go(q):
    from astropy.coordinates import SkyCoord
    k,a,b=q; ok=os.path.exists(f'{D}/det/{k}.npz') or image(q); g=gaia(q); m=''
    if ok:
        try:
            with L: detect(k,f'{D}/img/{k}.fits')
            if abs(SkyCoord(a,b,unit='deg').barycentrictrueecliptic.lat.deg)>15 and os.path.exists(f'{D}/img/{k}.fits'): os.remove(f'{D}/img/{k}.fits')
        except Exception as e: m=repr(e)[:150]
    C['n']+=1
    if not ok or g<0 or m: C['bad']+=1; print('FAILED',q,bool(ok),g,m,flush=True)
    if C['n']%50==0: print(C['n'],'of',N,'bad',C['bad'],round(time.time()-T0),'s',flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(NW) as ex: list(ex.map(go,P))
    print('done',C,round(time.time()-T0),'s')
