"""Refit a plate's WCS to Gaia DR4 (ICRS, stars moved to the plate's own epoch), with low- and high-order terms, and date it in the same fit.

  tangent-plane position of star at epoch t  =  polynomial(x, y) of total degree N          -> written as FITS TAN-SIP
                                              + shifts with magnitude and colour, (M, M^2, C) x (1, x, y)   (FITS WCS cannot hold these; kept in the JSON)
  star at epoch t = star at t0 + motion x (t - t0), so the date is one more linear parameter.

One polynomial covers the whole block. N = 7, or less if the plate has fewer than ten matched stars per coefficient; the logged date is never used.
Fit.cv() scores each order on held-out stars, as a check.
The date must be free: a WCS refit at a wrong epoch absorbs part of the star motions.

Usage: wcsfit.py ROOT OUT.json [-orderN] [-fits DIR] plates...    (ROOT laid out as for epoch_joint.py)"""
import bdpaths
import sys,json,csv,os,types,numpy as np
from scipy.spatial import cKDTree
SRC=os.path.join(os.path.dirname(os.path.abspath(__file__)),'epoch_joint.py'); REF=2017.5; ORDERS=(1,2,3,4,5,6,7)
f=lambda v:float(v) if v not in('','null',None) else np.nan
def frozen(root):
    a=sys.argv; sys.argv=['x',root,'-modeC']; m=types.ModuleType('ej'); exec(compile(open(SRC).read(),SRC,'exec'),m.__dict__); sys.argv=a; return m
def tan(ra,de,r0,d0):
    a=np.radians(ra-r0); d=np.radians(de); d0=np.radians(d0); q=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a)
    return np.degrees(np.c_[np.cos(d)*np.sin(a)/q,(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a))/q])*3600
def powers(N): return [(i,k-i) for k in range(N+1) for i in range(k,-1,-1)]
def poly(u,N):   # Legendre products: same space as the monomials, but well conditioned
    P=[np.ones(len(u))*1.0,]; A=[[np.ones(len(u)),u[:,j]] for j in(0,1)]
    for a in A:
        for n in range(1,max(N,1)): a.append(((2*n+1)*a[1]*a[n]-n*a[n-1])/(n+1))
    return np.column_stack([A[0][i]*A[1][j] for i,j in powers(N)])
def load(root,p,m=None):
    """All detections of the block (raw scan pixels, each counted once) and the Gaia stars a plate this deep should show."""
    m=m or frozen(root); T=m.T; det={}; cat={}; G=m.G
    for i,(ra,de) in enumerate(T):
        try: r=json.load(open(f'{root}/bar/tiles/{p}_{i}.json')); assert isinstance(r,list) and len(r)>1
        except Exception: continue
        n=0
        for x in csv.DictReader(r):
            v=(f(x['x_image']),f(x['y_image']),f(x['ra_deg']),f(x['dec_deg']))
            if np.isfinite(v).all(): det.setdefault(x['sextractor_number'],v+(i,)); n+=1
        s=np.where((abs((G[:,0]-ra)*np.cos(np.radians(de)))<.185)&(abs(G[:,1]-de)<.185))[0]; s=s[np.argsort(G[s,4])][:int(1.5*n)+10]
        for k in s: cat.setdefault(int(k),i)
    return np.array(list(det.values())),G[list(cat)],np.array(list(cat.values())),np.mean(T,0),m
def lsq(X,Y,w):   # normal equations: fast, and safe because the Legendre basis is well conditioned
    W=X*w[:,None]; return np.linalg.lstsq(W.T@W,W.T@(Y*w[:,None]),rcond=1e-11)[0]
class Fit:
    def __init__(s,root,p,shuffle=None,m=None,mag='plate',local=0):
        s.p=p; s.local=local; D,G,s.tc,c0,m=load(root,p,m); s.mag=mag
        if shuffle is not None: G=G.copy(); q=np.random.default_rng(shuffle).permutation(len(G)); G[:,2:4]=G[q,2:4]
        s.G=G; s.r0,s.d0=c0; s.px=D[:,:2]; s.x0=(s.px.min(0)+s.px.max(0))/2; s.h=(s.px.max(0)-s.px.min(0)).max()/2; s.u=(s.px-s.x0)/s.h; s.tile=D[:,4].astype(int)
        # starting map only: cubic from pixels to DASCH's approximate positions (used for the first match, then discarded)
        A=poly(s.u,3); Y=tan(D[:,2],D[:,3],s.r0,s.d0); w=np.ones(len(A))
        for _ in range(8): B=lsq(A,Y,w); e=np.hypot(*(Y-A@B).T); w=1/np.sqrt(1+(e/(2*np.median(e)+1e-6))**2)
        s.start=A@B
        k=np.cos(np.radians(G[:,1])); at=lambda t:tan(G[:,0]+G[:,2]/3.6e6/k*(t-REF),G[:,1]+G[:,3]/3.6e6*(t-REF),s.r0,s.d0); s.at=at; s.t0=s.scan()
    def scan(s):
        """Starting epoch: a cubic map refitted at each trial date, 1850-2030; lowest robust misfit wins. Uses positions only."""
        TT=np.arange(1850,2031,6.); C=[]; nb=10
        for t in TT:
            cat=s.at(t); pos=s.start; r2=None
            for rad in(12,8,5):
                g,d=s.match(pos,cat,rad)
                if len(g)<40: r2=None; break
                X=np.c_[poly(s.u[d],3),s.nuis(g,s.u[d])[:,:3]]; w=np.ones(len(g))
                for _ in range(5): B=lsq(X,cat[g],w); r2=((cat[g]-X@B)**2).sum(1); w=1/np.sqrt(1+r2)
                pos=poly(s.u,3)@B[:nb]
            C.append(np.log1p(r2).sum()+(len(cat)-len(g))*np.log1p(16.) if r2 is not None else len(cat)*np.log1p(16.))
        s.nmatch=len(g) if r2 is not None else 0; return float(TT[np.argmin(C)]) if np.ptp(C)>0 else None
    def order(s,top=7):
        """Highest order up to 7 that keeps ten matched stars per distortion coefficient."""
        for N in range(top,0,-1):
            if s.nmatch>=10*len(powers(N)): return N
        return None
    def nuis(s,g,u):
        M=(s.G[g,4]-13)/2; C=s.G[g,5]-.9; b=np.c_[M,M**2,C]; return np.c_[b,b*u[:,:1],b*u[:,1:]]
    def design(s,g,d,N):
        X=np.c_[poly(s.u[d],N),s.nuis(g,s.u[d])]
        if not s.local: return X
        ts=np.unique(s.tile); c=np.array([np.median(s.u[s.tile==t],0) for t in ts]); k=cKDTree(c).query(s.u[d])[1]; Z=(k[:,None]==np.arange(len(ts)))*1.0   # leftover offset (1) or offset and slope (2) of each 20' tile
        if s.local==1: return np.c_[X,Z]
        v=(s.u[d]-c[k])*6; return np.c_[X,Z,Z*v[:,:1],Z*v[:,1:]]
    def match(s,pos,cat,rad):
        """pos: predicted sky place of each detection. Mutual nearest neighbours."""
        a=cKDTree(pos); b=cKDTree(cat); r,j=a.query(cat); _,k=b.query(pos); g=np.where((r<rad)&(k[j]==np.arange(len(j))))[0]; return g,j[g]
    def run(s,N,t=None,free=True,train=None):
        """Fit order N. free=False holds the date at t. train: boolean over catalogue stars. Returns dict."""
        t=s.t0 if t is None else t; pos=s.start; B=None; sig=None; nb=len(powers(N))
        for it in range(30):
            rad=(12,8,5)[it] if it<3 else 3.5; cat=s.at(t)
            if B is not None:   # remove the magnitude and colour shifts star by star, at the star's own place
                pu=s.u[cKDTree(pos).query(cat)[1]]; cc=cat-s.nuis(np.arange(len(cat)),pu)@B[nb:nb+9]
            else: cc=cat
            g,d=s.match(pos,cc,rad)
            if train is not None: q=train[g]; g,d=g[q],d[q]
            if len(g)<nb+25: return None
            X=s.design(g,d,N); V=(s.at(t+1)-s.at(t-1))[g]/2; Y=cat[g]; mg=s.G[g,4]; sg=sig(mg) if sig else np.full(len(g),1.)
            w=1/sg if B is None else 1/np.sqrt(1+((Y-X@B)**2).sum(1)/sg**2/4)/sg
            for _ in range(5): B=lsq(X,Y,w); R=Y-X@B; w=1/np.sqrt(1+(R**2).sum(1)/sg**2/4)/sg
            P=(V-X@lsq(X,V,w))*w[:,None]; y=R*w[:,None]; A=(P*P).sum(); dt=-(P*y).sum()/A
            res=np.sqrt((R**2).sum(1)/2); ed=np.quantile(mg,np.linspace(0,1,7)); mid=[np.median(mg[(mg>=a)&(mg<=b)]) for a,b in zip(ed,ed[1:])]; sv=[max(np.median(res[(mg>=a)&(mg<=b)])/1.177*1.414,.05) for a,b in zip(ed,ed[1:])]
            sig=lambda m,mid=mid,sv=sv:np.interp(m,mid,sv)
            if free and it>=1: t+=float(np.clip(dt,-15,15))
            pos=poly(s.u,N)@B[:nb]
            if s.local: pos=pos.copy(); pos[d]=X@B-s.nuis(g,s.u[d])@B[nb:nb+9]
            if it>5 and (not free or abs(dt)<.005): break
        # jackknife over tiles: linear, weights held
        jk=[]; W=X*w[:,None]; VW=V*w[:,None]; YW=Y*w[:,None]; M0,MV,MY=W.T@W,W.T@VW,W.T@YW
        for k in np.unique(s.tc[g]):
            q=s.tc[g]==k; Wk=W[q]; I=np.linalg.pinv(M0-Wk.T@Wk,rcond=1e-11,hermitian=True); bv,by=I@(MV-Wk.T@VW[q]),I@(MY-Wk.T@YW[q]); q=~q; p=VW[q]-W[q]@bv; z=YW[q]-W[q]@by; jk.append(-(p*z).sum()/(p*p).sum())
        n=len(jk); jk=np.array(jk); sj=float(np.sqrt((n-1)/n*((jk-jk.mean())**2).sum())) if n>2 else np.nan
        return dict(t=t,formal=float(1/np.sqrt(A)),jack=sj,n=len(g),tiles=n,sig=float(np.median(res)/1.177*1.414),order=N,B=B,g=g,d=d,R=R,w=w,start=float(s.t0))
    def cv(s,orders=ORDERS,folds=4,t=None,seed=0):
        """Held-out scatter for each order (date free in training). Whole 20' tiles stay mixed; stars are held out at random."""
        rg=np.random.default_rng(seed); fo=rg.integers(0,folds,len(s.G)); O={}
        for N in orders:
            e=[]
            for k in range(folds):
                r=s.run(N,t=t,train=fo!=k)
                if r is None: e=None; break
                nb=len(powers(N)); pos=poly(s.u,N)@r['B'][:nb]; cat=s.at(r['t']); te=np.where(fo==k)[0]; pu=s.u[cKDTree(pos).query(cat)[1]]; cc=cat-s.nuis(np.arange(len(cat)),pu)@r['B'][nb:nb+9]
                g,d=s.match(pos,cc,6.); q=fo[g]==k; e.append(np.log1p(((pos[d[q]]-cc[g[q]])**2).sum(1)/r['sig']**2/2)*1.0+2*np.log(r['sig']))
            O[N]=(np.mean(np.concatenate(e)),np.std(np.concatenate(e))/np.sqrt(sum(map(len,e)))) if e else (np.inf,np.inf)
        return O
def choose(O):
    """Smallest order within one standard error of the best held-out score."""
    b=min(O,key=lambda n:O[n][0]); return min(n for n in O if O[n][0]<=O[b][0]+O[b][1])
def sip(s,r):
    """TAN-SIP header (pixel origin 1, as in SExtractor). Exact change of basis from the fitted polynomial; the inverse AP/BP terms are a fit."""
    from astropy.io import fits
    N=r['order']; nb=len(powers(N)); mg=np.median(s.G[r['g'],4]); cl=np.median(s.G[r['g'],5]); M=(mg-13)/2; b=np.array([M,M**2,cl-.9])
    k=np.linspace(-1,1,2*N+5); uu=np.array([(a,c) for a in k for c in k]); Z=poly(uu,N)@r['B'][:nb]+np.c_[b*np.ones((len(uu),1)),b*uu[:,:1],b*uu[:,1:]]@r['B'][nb:nb+9]   # positions for a typical star
    mono=lambda q:np.column_stack([q[:,0]**i*q[:,1]**j for i,j in powers(N)]); c=np.linalg.lstsq(mono(uu),Z/3600,rcond=None)[0]; ix={ij:n for n,ij in enumerate(powers(N))}
    # move CRPIX to where the polynomial is zero, so the constant term vanishes
    q=np.zeros(2)
    for _ in range(30):
        F=mono(q[None])@c; J=np.array([[sum(c[ix[i,j],a]*i*q[0]**(i-1)*q[1]**j for i,j in powers(N) if i),sum(c[ix[i,j],a]*j*q[0]**i*q[1]**(j-1) for i,j in powers(N) if j)] for a in(0,1)]); q=q-np.linalg.solve(J,F[0])
    Z2=mono(uu+0*q)@c; loc=uu-q; c2=np.linalg.lstsq(mono(loc)[:,1:],Z2,rcond=None)[0]; pw=powers(N)[1:]
    CD=np.array([[c2[pw.index((1,0)),a],c2[pw.index((0,1)),a]] for a in(0,1)])/s.h; H=fits.Header(); H['WCSAXES']=2; H['CTYPE1']='RA---TAN-SIP' if N>1 else 'RA---TAN'; H['CTYPE2']='DEC--TAN-SIP' if N>1 else 'DEC--TAN'
    H['CUNIT1']=H['CUNIT2']='deg'; H['RADESYS']='ICRS'; H['CRVAL1'],H['CRVAL2']=s.r0%360,s.d0; H['CRPIX1'],H['CRPIX2']=s.x0+q*s.h
    for a in(0,1):
        for b_ in(0,1): H[f'CD{a+1}_{b_+1}']=CD[a,b_]
    if N>1:
        H['A_ORDER']=H['B_ORDER']=N; I=np.linalg.inv(CD); K={}
        for n,(i,j) in enumerate(pw):
            if i+j<2: continue
            v=I@(c2[n]/s.h**(i+j)); H[f'A_{i}_{j}'],H[f'B_{i}_{j}']=v; K[i,j]=v
        g=np.unique(np.round(s.px),axis=0)-(s.x0+q*s.h); fw=g+sum(np.outer(g[:,0]**i*g[:,1]**j,v) for (i,j),v in K.items()); sc=np.abs(fw).max(); V=mono(fw/sc)[:,1:]; iv=np.linalg.lstsq(V,g-fw,rcond=None)[0]; H['AP_ORDER']=H['BP_ORDER']=N
        for n,(i,j) in enumerate(pw): H[f'AP_{i}_{j}'],H[f'BP_{i}_{j}']=iv[n]/sc**(i+j)
    H['EPOCHFIT']=(round(r['t'],3),'[yr] plate epoch from star motions'); H['EPOCHERR']=(round(1.7*max(r['formal'],r['jack']),3),'[yr] 1 sigma'); H['WCSREF']=('Gaia DR4','moved to EPOCHFIT'); H['WCSNSTAR']=r['n']; H['WCSRMS']=(round(r['sig'],3),'[arcsec] robust, per axis'); H['WCSGMAG']=(round(float(mg),2),'solution is for a star of this G magnitude'); H['WCSBPRP']=(round(float(cl),2),'and this BP-RP colour'); return H
def check(s,r,H):
    """astropy's reading of the header against the fit itself (arcsec, worst case over matched detections)."""
    from astropy.wcs import WCS
    W=WCS(H); d=r['d']; sky=W.all_pix2world(s.px[d],1); nb=len(powers(r['order'])); mg=H['WCSGMAG']; b=np.array([(np.median(s.G[r['g'],4])-13)/2,((np.median(s.G[r['g'],4])-13)/2)**2,np.median(s.G[r['g'],5])-.9]); u=s.u[d]
    want=poly(u,r['order'])@r['B'][:nb]+np.c_[b*np.ones((len(u),1)),b*u[:,:1],b*u[:,1:]]@r['B'][nb:nb+9]; e=np.hypot(*(tan(sky[:,0],sky[:,1],s.r0,s.d0)-want).T).max()
    q=W.wcs_world2pix(sky,1)-np.array([H['CRPIX1'],H['CRPIX2']]); N=r['order']; back=q.copy()   # inverse polynomial, as the SIP convention defines it
    if N>1:
        for a,K in enumerate(('AP','BP')): back[:,a]+=sum(H[f'{K}_{i}_{j}']*q[:,0]**i*q[:,1]**j for i,j in powers(N)[1:])
    return float(e),float(np.hypot(*(back+np.array([H['CRPIX1'],H['CRPIX2']])-s.px[d]).T).max())
def date(root,p,order=None,shuffle=None,m=None,local=0):
    s=Fit(root,p,shuffle,m,'plate',local)
    if s.t0 is None: return None,None,None
    N=order or s.order()
    return s,(s.run(N) if N else None),None
def job(a):
    root,p,order,d=a; os.environ.setdefault('OMP_NUM_THREADS','1')
    try: s,r,O=date(root,p,order)
    except np.linalg.LinAlgError: return p,None
    if r is None: return p,None
    H=sip(s,r); e=check(s,r,H)
    if d:
        from astropy.io import fits
        os.makedirs(d,exist_ok=True); fits.PrimaryHDU(header=H).writeto(f'{d}/{p}.wcs.fits',overwrite=True)
    return p,dict({k:r[k] for k in('t','formal','jack','n','tiles','sig','order','start')},cv={str(k):v for k,v in (O or {}).items()},magcolour=r['B'][len(powers(r['order'])):][:9].tolist(),sip_error=e[0],inverse_error_px=e[1])
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    a=sys.argv[1:]; root,out=map(bdpaths.root,a[:2]); order=next((int(x[6:]) for x in a if x.startswith('-order')),None); d=a[a.index('-fits')+1] if '-fits' in a else None; ps=[x for x in a[2:] if x[0]!='-' and x!=d]
    with ProcessPoolExecutor(8) as ex: R=dict(ex.map(job,[(root,p,order,d) for p in ps]))
    for p,r in R.items(): print(p,'no date' if not r else f"{r['t']:.2f} +- {1.7*max(r['formal'],r['jack']):.2f}  order {r['order']}  n {r['n']}  rms {r['sig']:.2f}\"  SIP vs fit {r['sip_error']*1000:.3f} mas  inverse {r['inverse_error_px']:.3f} px")
    json.dump(R,open(out,'w'))
