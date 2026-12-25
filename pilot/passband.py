"""Effective wavelength of a plate from star brightness order alone.
For each trial wavelength, predict every star's magnitude there, fit a smooth monotone-ish response curve
(plate instrumental magnitude vs predicted magnitude, plus per-tile zero points), and keep the wavelength with least scatter.
Two star models: 'syn' = Gaia XP synthetic UBVRI interpolated in 1/wavelength; 'teff' = blackbody at the Gaia temperature, scaled to G.
Uses no filter label, no DASCH colour term, no DASCH calibrated magnitude."""
import bdpaths
import json,csv,sys,os,glob,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.root(sys.argv[1]); T=json.load(open(S+'/bar/tiles.json'))
f=lambda v:float(v) if v not in('','null',None) else np.nan
g=[r for r in csv.DictReader(open(S+'/bar/gspc.csv'))]
A=np.array([[f(r[k]) for k in('ra','dec','phot_g_mean_mag','teff_gspphot','u_jkc_mag','b_jkc_mag','v_jkc_mag','r_jkc_mag','i_jkc_mag','ruwe')] for r in g])
WB=np.array([366.,438.,545.,641.,798.])          # Johnson-Kron-Cousins effective wavelengths, nm
LAM=np.arange(350,811,5.)
def pred(s,model):
    if model=='syn':
        x=1/WB[::-1]; q=1/LAM; M=s[:,4:9][:,::-1]; out=np.empty((len(s),len(LAM)))
        for i,l in enumerate(q):
            k=np.clip(np.searchsorted(x,l)-1,0,3); w=(l-x[k])/(x[k+1]-x[k]); out[:,i]=M[:,k]*(1-w)+M[:,k+1]*w
        return out
    b=lambda l,t:-2.5*np.log10(1/(np.exp(1.4388e7/(l*t))-1))
    t=s[:,3][:,None]; return s[:,2][:,None]+b(LAM[None,:],t)-b(622.,t)
def stars(p,ntile=36):
    R=[]
    for i in range(ntile):
        o=f'{S}/bar/tiles/{p}_{i}.json'
        try: r=json.load(open(o)); assert isinstance(r,list) and len(r)>5
        except Exception: continue
        d=np.array([[f(x['ra_deg']),f(x['dec_deg']),f(x['mag_iso'])] for x in csv.DictReader(r)]); d=d[np.isfinite(d).all(1)]
        if len(d)<8: continue
        ra,de=T[i]; c=np.cos(np.radians(de)); s=A[(abs((A[:,0]-ra)*c)<.18)&(abs(A[:,1]-de)<.18)]
        dist=np.hypot((s[:,None,0]-d[None,:,0])*c,s[:,None,1]-d[None,:,1])*3600; off=np.zeros(2)
        for rad in(12,6):
            j=dist.argmin(1); k=dist.argmin(0); ok=(dist[np.arange(len(j)),j]<rad)&(k[j]==np.arange(len(j)))
            if ok.sum()<5: break
            off=np.median(np.c_[(d[j[ok],0]-s[ok,0])*c,d[j[ok],1]-s[ok,1]],0); dist=np.hypot((s[:,None,0]-d[None,:,0])*c+off[0],s[:,None,1]-d[None,:,1]+off[1])*3600
        j=dist.argmin(1); k=dist.argmin(0); ok=(dist[np.arange(len(j)),j]<5)&(k[j]==np.arange(len(j)))
        R+=[np.r_[s[a],d[j[a],2],i] for a in np.where(ok)[0]]
    return np.array(R)
def curve(s,model):
    P=pred(s,model); y=s[:,-2]; t=s[:,-1].astype(int); ut=np.unique(t); Z=(t[:,None]==ut[None,1:]).astype(float); C=[]; sc=None
    for i in range(len(LAM)):
        x=P[:,i]; lo,hi=np.percentile(x,[2,98]); u=(x-lo)/(hi-lo); kn=np.linspace(0,1,5)[1:-1]
        X=np.c_[np.ones(len(x)),u,u**2,u**3,*[np.clip(u-k,0,None)**3 for k in kn],Z]; w=np.ones(len(x))
        for _ in range(12):
            b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; r=y-X@b; m=1.4826*np.median(abs(r)); w=1/np.sqrt(1+(r/(2*m))**2)
        C.append(m)
        C[-1]=np.sqrt(np.sum((w*r)**2)/np.sum(w**2))
    return np.array(C)
def best(C):
    i=int(np.argmin(C)); 
    if i in(0,len(C)-1): return LAM[i]
    q=np.polyfit(LAM[i-1:i+2]-LAM[i],C[i-1:i+2],2); return LAM[i]-q[1]/2/q[0]
def job(p):
    s=stars(p); o={'plate':p,'n':0}
    if len(s)<40: return o
    for m in('syn','teff'):
        need=[4,5,6,7,8] if m=='syn' else [2,3]
        q=s[np.isfinite(s[:,need]).all(1)]; o['n' if m=='syn' else 'nt']=len(q)
        if len(q)<40: continue
        C=curve(q,m); o[m]=best(C); o[m+'_scat']=float(C.min()); rg=np.random.default_rng(1); bs=[best(curve(q[rg.integers(0,len(q),len(q))],m)) for _ in range(12)]; o[m+'_err']=float(1.4826*np.median(abs(np.array(bs)-np.median(bs)))); 
        if m=='syn': o['curve']=[round(float(v),4) for v in C]
    return o
if __name__=='__main__':
    ps=sys.argv[2:] or sorted({os.path.basename(x).rsplit('_',1)[0] for x in glob.glob(S+'/bar/tiles/*.json')})
    cls={}
    for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))): cls[r['series']+r['platenum'].zfill(5)]=(r['class'],r['medianColortermApass'],r['expdate'][:10])
    with ProcessPoolExecutor(6) as ex: O=list(ex.map(job,ps))
    print('plate     date        label  DASCHcol | n    lam_syn  +-  scatter | n    lam_Teff  +-  scatter')
    for o in sorted(O,key=lambda o:o.get('syn',0)):
        c=cls.get(o['plate'],('?','?','?')); o['class'],o['dcol']=c[0],c[1]
        print(f"{o['plate']:9s} {c[2]:10s} {c[0]:5s} {c[1]:>7s} | {o['n']:4d} "+(f"{o['syn']:6.0f} {o['syn_err']:4.0f} {o['syn_scat']:.3f}" if 'syn' in o else 'too few')+(f" | {o['nt']:4d} {o['teff']:6.0f} {o['teff_err']:4.0f} {o['teff_scat']:.3f}" if 'teff' in o else ''))
    json.dump(O,open(S+'/bar/passband.json','w'))
