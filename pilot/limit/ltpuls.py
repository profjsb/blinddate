"""Variable-star clock: likelihood of each trial time from the brightness of catalogued variables on ONE plate.
Templates come from the other DASCH plates (the test plate and every other exposure within 0.5 d of its logged time are removed);
for each variable a local harmonic fit (period re-fitted) over the window +- pad gives predicted magnitude and scatter.
Filter-aware version. The plate's effective wavelength lam (nm) is fitted first, from its stars (tbfilter.py). Templates come from blue plates only.
If lam > 500 the template is carried to the plate's filter: its swing is scaled by the ratio of Gaia's peak-to-peak amplitudes interpolated to lam and to 430 nm
(class median if the star has none), its mean is shifted by the small offset measured on Damon plates, and Miras, whose colours Gaia does not give, are left out.
usage: import varclock2; out = varclock2.clock(S, plate, tgrid, lam=430.)"""
import json,csv,re,os,sys,numpy as np
DEPTH=6.      # mag above the local plate limit; brighter stars read too faint (satlim.py)
def shallow(m,l,g):
    """points whose plate is not too deep for this star"""
    return g&~(l-np.median(m[g])>DEPTH) if g.any() else g
CFG={'M':(2,2500,.0,np.inf),'RRAB':(5,5000,.0,.02),'RRC':(3,5000,.0,.02),'HADS':(4,5000,.0,.01),'EA':(0,0,0,.02)}   # harmonics, pad (d), -, max time error (d)
def load(S,name,plate):
    r=[x for x in csv.DictReader(json.load(open(f"{S}/show/lc/{name.replace(' ','_').replace('/','_')}.json"))) if x['date_jd']]
    se=re.match('[a-z]+',plate)[0]; no=int(plate[len(se):]); own=[x for x in r if x['series']==se and int(x['plate_number'])==no]
    t0=float(json.load(open(S+'/show/plates.json'))[plate+'_jd']) if False else None
    from astropy.time import Time; tl=Time(json.load(open(S+'/show/plates.json'))[plate][2].rstrip('Z')).jd
    r=[x for x in r if not(x['series']==se and int(x['plate_number'])==no) and abs(float(x['date_jd'])-tl)>.5]; return r,own
def arr(r,c): return np.array([float(x[c]) if x[c] not in('',None) else np.nan for x in r])
def design(ph,K): return np.column_stack([np.ones(len(ph))]+[f(2*np.pi*k*ph) for k in range(1,K+1) for f in(np.cos,np.sin)])
NONBLUE=('dny','dsy','dnr','dsr')        # Damon yellow and red cameras
XB=1/np.array([777.,622.,511.]); _G={}
def gaia(S):
    if S not in _G:
        import glob; f=lambda v:float(v) if v.strip() else np.nan; q=[]
        for o in glob.glob(S+'/gv/rr_*.tsv'):
            for l in open(o):
                x=l.rstrip('\n').split('\t')
                if len(x)==15 and x[0].strip().isdigit(): q.append([f(x[i]) for i in(1,2,14,12,13)])     # ra dec, amplitude RP G BP
        _G[S]=np.array(q)
    return _G[S]
def swing(S,v,lam):
    """amplitude at lam over amplitude at 430 nm"""
    G=gaia(S); d=np.hypot((G[:,0]-v['ra'])*np.cos(np.radians(v['dec'])),G[:,1]-v['dec'])*3600; k=int(np.argmin(d)); a=np.log(G[k,2:5]) if d[k]<5 else np.full(3,np.nan)
    if not np.isfinite(a).all(): a=np.log(np.nanmedian(G[:,2:5]/G[:,3:4],axis=0))
    s=np.polyfit(XB,a,1)[0]; return float(np.exp(s*(1/lam-1/430.)))
def rob(A,y,s0=.2,lam=.3):
    # robust harmonic fit; the ridge (growing as harmonic^2) stops the curve overshooting where the phase coverage is thin
    w=np.ones(len(y)); K=(A.shape[1]-1)//2; R=np.diag(np.r_[0,np.repeat(np.arange(1,K+1)**2,2)]*lam)
    for _ in range(6): c=np.linalg.lstsq(np.vstack([A*w[:,None],R]),np.r_[y*w,np.zeros(len(R))],rcond=None)[0]; z=(y-A@c)/s0; w=1/np.sqrt(1+z*z/2)
    return c,np.log1p(((y-A@c)/s0)**2/2).sum()
def clock(S,plate,tg,lam=430.,verbose=True,types=('M','RRAB','RRC','HADS')):
    out={}; lim=float(json.load(open(S+'/show/plates.json'))[plate][4])
    for v in json.load(open(S+'/show/vars.json')):
        if plate not in v['plates'] or v['type'] not in types or (lam>500 and v['type']=='M'): continue
        K,pad,_,ta=CFG[v['type']]; r,own=load(S,v['name'],plate);
        if not own:
            if verbose: print('  ',v['name'],v['type'],'not measured on the plate');
            continue
        r=[x for x in r if x['series'] not in NONBLUE]; o=own[0]; m0=float(o['magcal_magdep']) if o['magcal_magdep'] else None; l0=float(o['limiting_mag_local'] or lim)
        if m0 is None and v['type']!='M': continue
        t=arr(r,'date_jd'); m=arr(r,'magcal_magdep'); e=arr(r,'magcal_local_rms'); dt=arr(r,'time_accuracy_days'); g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=ta)&(t>tg[0]-pad)&(t<tg[-1]+pad)
        # drop gross outliers relative to catalogued range
        g&=(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5)
        g=shallow(m,arr(r,'limiting_mag_local'),g)
        if g.sum()<40:
            if verbose: print('  ',v['name'],v['type'],'too few template points',g.sum());
            continue
        tt,mm=t[g],m[g]; tc=.5*(tg[0]+tg[-1]); base=np.ptp(tt); P0=v['P']; f0=1/P0; span=.02 if v['type']=='M' else 4e-5
        fs=f0*(1+np.arange(-span,span,.12/base/f0)); cs=[rob(design((tt-tc)*f,min(K,2)),mm,.4 if v['type']=='M' else .2)[1] for f in fs]; f=fs[int(np.argmin(cs))]
        fs=f+np.linspace(-1,1,21)*.12/base; cs=[rob(design((tt-tc)*q,K),mm,.4 if v['type']=='M' else .2)[1] for q in fs]; f=fs[int(np.argmin(cs))]
        A=design((tt-tc)*f,K); c,_=rob(A,mm); res=mm-A@c; sd=max(1.4826*np.median(abs(res-np.median(res))),.1); G=design(np.linspace(0,1,400,endpoint=False),K)@c; G=np.clip(G,v['max']-1,v['max']+v['amp']+1); q=swing(S,v,lam) if lam>500 else 1.; amp=np.ptp(G); red=np.std(mm)
        if amp<2*sd:
            if verbose: print('  ',v['name'],v['type'],f'template too weak: amp {amp:.2f} scatter {sd:.2f}');
            continue
        if l0-np.median(G)>DEPTH:
            if verbose: print('  ',v['name'],v['type'],f'too bright for this plate: {np.median(G):.1f}, limit {l0:.1f}');
            continue
        if lam>500: G=G.mean()+.1+q*(G-G.mean()); sd=np.hypot(sd,.1)      # to the plate's filter; 0.1 mag = measured mean offset and its star-to-star scatter
        ph=((tg-tc)*f)%1; L=G[(ph*400).astype(int)%400]
        if m0 is not None: l=.93*np.exp(-.5*((m0-L)/sd)**2)/sd/2.507+.07/6
        else:
            from scipy.stats import norm; l=.93*norm.cdf((L-l0)/np.hypot(sd,.4))+.07
        out[v['name']]=(np.log(l),v['type']);
        if verbose: print('  ',v['name'],v['type'],f'P {1/f:.6f} d amp {amp:.2f} scatter {sd:.2f} n {g.sum()}; on plate',m0 if m0 is not None else f'>{l0}',f'; fraction of times within 2 sigma {np.mean(abs(L-(m0 if m0 is not None else l0))<2*sd):.2f}')
    return out
