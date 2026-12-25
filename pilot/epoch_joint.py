"""Blind Date v2: one joint robust linear fit per plate. Date is a linear parameter once stars are matched.
Per 20' tile: affine + magnitude (linear, quadratic) + colour, separately in x and y. Shared: the date.
Noise floor depends on magnitude and is measured from the plate itself. Catalogue: Gaia DR4 to G=17.5.
The starting epoch comes from a scan over 1850-2030 using only the plate positions. The logged date is read only for the printout."""
import bdpaths
import json,csv,sys,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.root(sys.argv[1]); T=json.load(open(S+'/bar/tiles.json')); REF=2017.5
f=lambda v:float(v) if v not in('','null',None) else np.nan
G=np.array([[f(r[k]) for k in('ra','dec','pmra','pmdec','phot_g_mean_mag','bp_rp','ruwe')] for r in csv.DictReader(open(S+'/bar/g4.csv'))]); G=G[np.isfinite(G[:,2])]; G[:,5]=np.where(np.isfinite(G[:,5]),G[:,5],.9)
BOX=None; PIX='-sky' not in sys.argv; LEAK=[]; MODE=[a[5:] for a in sys.argv if a.startswith('-mode')]; MODE=MODE[0] if MODE else 'A'
def load(p):
    L=[]
    for i,(ra,de) in enumerate(T):
        try: r=json.load(open(f'{S}/bar/tiles/{p}_{i}.json')); assert isinstance(r,list) and len(r)>8
        except Exception: continue
        d=np.array([[f(x['ra_deg']),f(x['dec_deg']),f(x['x_image']),f(x['y_image'])] for x in csv.DictReader(r)]); d=d[np.isfinite(d).all(1)]; c=np.cos(np.radians(de))
        if PIX:   # raw scan pixels only: a single affine map per tile turns them into approximate sky offsets
            q=(d[:,2:]-d[:,2:].mean(0))/600; X=np.c_[np.ones(len(q)),q]; w=np.ones(len(q))
            for _ in range(8): b=np.linalg.lstsq(X*w[:,None],d[:,:2]*w[:,None],rcond=None)[0]; e=np.hypot(*((d[:,:2]-X@b)*3600).T); w=1/np.sqrt(1+(e/(2*np.median(e)+1e-6))**2)
            LEAK.append(np.median(e)); d=np.c_[X@b,d[:,2:]]
        d=d[:,:2]
        s=G[(abs((G[:,0]-ra)*c)<.185)&(abs(G[:,1]-de)<.185)]
        if BOX: s=s[(abs((s[:,0]-130.1)*c)<BOX)&(abs(s[:,1]-19.67)<BOX)]
        n=len(d); s=s[np.argsort(s[:,4])][:int(1.5*n)+10]      # keep roughly as many catalogue stars as the plate shows
        if len(s)<10: continue
        L.append((i,np.c_[(d[:,0]-ra)*c,d[:,1]-de]*3600,np.c_[(s[:,0]-ra)*c,s[:,1]-de]*3600,s[:,2:4]/1000,s[:,4],s[:,5]))
    return L
def match(cat,d,rad):
    D=np.hypot(cat[:,None,0]-d[None,:,0],cat[:,None,1]-d[None,:,1]); j=D.argmin(1); k=D.argmin(0); a=np.arange(len(j)); return np.where((D[a,j]<rad)&(k[j]==a))[0],j
def design(x,m,c):
    u=x/600; M=(m-13)/2; b=[np.ones(len(x)),u,M,M**2,c-.9]        # A
    if MODE=='B': b=[np.ones(len(x)),u,M,c-.9]                      # as v1
    if MODE=='C': b+=[u[:,0]**2,u[:,1]**2,u[:,0]*u[:,1]]            # A + quadratic plate terms
    return np.column_stack(b)
def tile(t,L,B,rad):
    i,d,x,pm,m,c=L; cat=x+pm*(t-REF); X=design(x,m,c); a,j=match(cat+(X@B if B is not None else 0),d,rad); return a,j,X,cat
def scan(L,sh):
    TT=np.arange(1850,2031,6.); C=np.zeros(len(TT))
    for l in L:
        for q,t in enumerate(TT):
            B=None
            for rad in(12,6,4):
                a,j,X,cat=tile(t,l,B,rad)
                if len(a)<10: break
                Y=l[1][j[a]]-cat[a]; w=np.ones(len(a)); Xa=X[a][:,[0,1,2]] if len(a)<25 else X[a]
                for _ in range(4):
                    b=np.linalg.lstsq(Xa*w[:,None],Y*w[:,None],rcond=None)[0]; r2=((Y-Xa@b)**2).sum(1); w=1/np.sqrt(1+r2/1.0)
                B=np.zeros((X.shape[1],2)); B[:b.shape[0]]=b
            C[q]+=(np.log1p(r2)).sum()+(len(l[2])-len(a))*np.log1p(16.) if len(a)>=10 else len(l[2])*np.log1p(16.)
    return TT[np.argmin(C)]
def solve(R,skip=None):
    """R: per tile (X,Y,pm,mag). Returns date offset, formal error."""
    A=0;b=0;out=[]
    for k,(X,Y,pm,w) in enumerate(R):
        if k==skip: continue
        W=w[:,None]; Q,_=np.linalg.qr(X*W); P=pm*W; P=P-Q@(Q.T@P); y=Y*W; y=y-Q@(Q.T@y); A+=(P*P).sum(); b+=(P*y).sum()
    return b/A,1/np.sqrt(A)
def fit(p,seed=None):
    L=load(p)
    if seed is not None:
        rg=np.random.default_rng(seed); L=[(i,d,x,pm[rg.permutation(len(pm))],m,c) for i,d,x,pm,m,c in L]
    if len(L)<3: return None
    t=t0=scan(L,seed); Bs=[None]*len(L); sig=lambda m:np.full(len(m),.5)
    for it in range(14):
        R=[];res=[];mg=[];keep=[]
        for k,l in enumerate(L):
            B=Bs[k]
            for rad in((12,6,4) if B is None else (3.5,)):
                a,j,X,cat=tile(t,l,B,rad)
                if len(a)<14: break
                Y=l[1][j[a]]-cat[a]; s=sig(l[4][a]); w=np.ones(len(a))
                if B is not None: r2=((Y-X[a]@B)**2).sum(1)/s**2/2; w=1/np.sqrt(1+r2/2)
                w=w/s
                for _ in range(5):
                    B=np.linalg.lstsq(X[a]*w[:,None],Y*w[:,None],rcond=None)[0]; r=Y-X[a]@B; w=1/np.sqrt(1+(r**2).sum(1)/s**2/4)/s
            if len(a)<14: Bs[k]=None; continue
            Bs[k]=B; R.append((X[a],Y,l[3][a],w)); res.append(np.sqrt((r**2).sum(1)/2)); mg.append(l[4][a]); keep.append(k)
        if len(R)<3: return None
        dt,e=solve(R); dt=np.clip(dt,-15,15); t+=dt
        res=np.concatenate(res); mg=np.concatenate(mg); ed=np.quantile(mg,np.linspace(0,1,7)); mid=[np.median(mg[(mg>=a)&(mg<=b)]) for a,b in zip(ed,ed[1:])]; sv=[max(np.median(res[(mg>=a)&(mg<=b)])/1.177*1.414,.05) for a,b in zip(ed,ed[1:])]
        sig=lambda m,mid=mid,sv=sv:np.interp(m,mid,sv)
        if it>4 and abs(dt)<.005: break
    n=len(R); jk=np.array([solve(R,k)[0] for k in range(n)]); sj=np.sqrt((n-1)/n*((jk-jk.mean())**2).sum())
    return dict(t=t,formal=e,jack=float(sj),n=len(res),tiles=n,sig=float(np.median(res)/1.177*1.414),start=float(t0))
def setbox(b):
    global BOX; BOX=b
def job(a):
    try: return a[0],fit(*a)
    except np.linalg.LinAlgError: return a[0],None
if __name__=='__main__':
    ps=[a for a in sys.argv[3:] if a[0]!='-']; 
    for a in sys.argv[3:]:
        if a.startswith('-box'): BOX=float(a[4:])
    null='-null' in sys.argv
    from astropy.time import Time
    yr={}
    for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))):
        if r['expdate']: yr.setdefault(r['series']+r['platenum'].zfill(5),r['expdate'].rstrip('Z'))
    with ProcessPoolExecutor(6,initializer=setbox,initargs=(BOX,)) as ex: O=dict(ex.map(job,[(p,1 if null else None) for p in ps]))
    D=[];Z=[]
    for p in ps:
        o=O[p]; y=Time(yr[p]).decimalyear
        if not o: print(p,'%.2f'%y,'too few stars'); continue
        o['log']=y; d=o['t']-y; D.append(d); Z.append(d/max(o['formal'],o['jack'])); print(f"{p:9s} {y:8.2f} {o['t']:8.2f} {d:+6.2f}  formal {o['formal']:.2f} jack {o['jack']:.2f}  sig {o['sig']:.2f}\" n {o['n']:5d} tiles {o['tiles']} start {o['start']:.0f}")
    D=np.array(D); Z=np.array(Z); print('N %d mean %+.2f median %+.2f med|d| %.2f rms %.2f within 1yr %d  rms(z) %.2f'%(len(D),D.mean(),np.median(D),np.median(abs(D)),np.sqrt((D**2).mean()),(abs(D)<1).sum(),np.sqrt((Z**2).mean())))
    json.dump(O,open(bdpaths.root(sys.argv[2]),'w'))
