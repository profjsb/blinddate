"""Date DSS-I cutouts from star motions with the paper's own fit (wcsfit.Fit): full WCS refit, magnitude and colour shifts, date free. Gaia DR3 positions (epoch 2016).
Never reads DATE-OBS for the fit; it is copied to the output for scoring. usage: dssfit.py DIR OUT.json [-top N] [-shuffle] [ids...]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,json,glob,types,numpy as np
import wcsfit as F
F.REF=2016.0; D=bdpaths.root(sys.argv[1]); TOP=int(sys.argv[sys.argv.index('-top')+1]) if '-top' in sys.argv else 5; SH=5 if '-shuffle' in sys.argv else None
def stars(k):
    o=[]
    for l in open(f'{D}/gaia/{k}.tsv'):
        x=[v.strip() for v in l.rstrip('\n').split('\t')]
        if len(x)==8 and x[0][:1].isdigit() and all(v.strip() for v in x[1:5]) and x[6].strip():
            r=float(x[5]) if x[5].strip() else 9.
            if r<1.4: o.append([float(x[1]),float(x[2]),float(x[3]),float(x[4]),float(x[6]),float(x[7]) if x[7].strip() else np.nan])
    G=np.array(o); G[np.isnan(G[:,5]),5]=np.nanmedian(G[:,5]); return G
def load(root,p,m=None):
    z=np.load(f'{D}/det/{p}.npz'); G=stars(p); ok=(z['npix']>=6)&(z['a']/np.maximum(z['b'],.1)<2.2); i=np.where(ok)[0]; i=i[np.argsort(-z['f'][i])][:int(1.6*len(G))+30]      # brightest detections, a few more than there are stars
    x,y=z['x'][i],z['y'][i]; ra,de=z['ra'][i],z['dec'][i]; h=json.loads(str(z['hdr'])); W,H=h['NAXIS1'],h['NAXIS2']; T=(np.minimum((x/W*4).astype(int),3)*4+np.minimum((y/H*4).astype(int),3)).clip(0,15)
    c0=(float(np.median(ra)) if np.ptp(ra)<180 else float(np.median((ra+180)%360)-180)%360,float(np.median(de))); q=F.tan(G[:,0],G[:,1],*c0); dd=F.tan(ra,de,*c0); lo,hi=dd.min(0),dd.max(0); s=((q>lo-15)&(q<hi+15)).all(1); G,q=G[s],q[s]
    tc=((q-lo)/(hi-lo)*4).astype(int).clip(0,3); return np.c_[x,y,ra,de,T],G,tc[:,0]*4+tc[:,1],np.array(c0),None
F.load=load
def job(p):
    try:
        h=json.loads(str(np.load(f'{D}/det/{p}.npz')['hdr'])); o=dict(id=p,**{k:h.get(k) for k in('SURVEY','REGION','PLATEID','PLTLABEL','DATE-OBS','EXPOSURE','EMULSION','FILTER','OBSHA','OBSZD','PLATERA','PLATEDEC','SITELAT','SITELONG','CNPIX1','CNPIX2','XPIXELSZ','PLTGRADE')})
        s=F.Fit(D,p,SH); o.update(nstar=len(s.G),ndet=len(s.px),ra=s.r0,dec=s.d0)
        if s.t0 is None: return dict(o,fail='no match')
        n=s.order(TOP); r=s.run(n) if n else None
        if r is None: return dict(o,fail='too few stars',nmatch=int(s.nmatch))
        return dict(o,t=r['t'],formal=r['formal'],jack=r['jack'],n=r['n'],rms=r['sig'],order=r['order'],start=r['start'],pm=float(np.median(np.hypot(*s.G[r['g'],2:4].T))))
    except Exception as e: return dict(id=p,fail=repr(e)[:200])
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    a=[x for x in sys.argv[3:] if x[:1].isdigit() and len(x)>3]; P=a or sorted(os.path.basename(f)[:-4] for f in glob.glob(D+'/det/*.npz') if os.path.exists(f"{D}/gaia/{os.path.basename(f)[:-4]}.tsv"))
    with ProcessPoolExecutor(10) as ex: R=list(ex.map(job,P,chunksize=4))
    json.dump(R,open(bdpaths.root(sys.argv[2]),'w')); print(len(R),'images, dated',sum('t' in r for r in R))
