"""Variable-star clock: likelihood of each trial time from the brightness of catalogued variables on ONE plate.
Templates come from the other DASCH plates (the test plate and every other exposure within 0.5 d of its logged time are removed);
for each variable a local harmonic fit (period re-fitted) over the window +- pad gives predicted magnitude and scatter.
usage: import varclock; lnL,info = varclock.clock(S, plate, tgrid)"""
import json,csv,re,os,sys,numpy as np
CFG={'M':(2,2500,.0,np.inf),'RRAB':(5,5000,.0,.02),'RRC':(3,5000,.0,.02),'HADS':(4,5000,.0,.01),'EA':(0,0,0,.02)}   # harmonics, pad (d), -, max time error (d)
def load(S,name,plate):
    r=[x for x in csv.DictReader(json.load(open(f"{S}/show/lc/{name.replace(' ','_').replace('/','_')}.json"))) if x['date_jd']]
    se=re.match('[a-z]+',plate)[0]; no=int(plate[len(se):]); own=[x for x in r if x['series']==se and int(x['plate_number'])==no]
    t0=float(json.load(open(S+'/show/plates.json'))[plate+'_jd']) if False else None
    from astropy.time import Time; tl=Time(json.load(open(S+'/show/plates.json'))[plate][2].rstrip('Z')).jd
    r=[x for x in r if not(x['series']==se and int(x['plate_number'])==no) and abs(float(x['date_jd'])-tl)>.5]; return r,own
def arr(r,c): return np.array([float(x[c]) if x[c] not in('',None) else np.nan for x in r])
def design(ph,K): return np.column_stack([np.ones(len(ph))]+[f(2*np.pi*k*ph) for k in range(1,K+1) for f in(np.cos,np.sin)])
def rob(A,y,s0=.2,lam=.3):
    # robust harmonic fit; the ridge (growing as harmonic^2) stops the curve overshooting where the phase coverage is thin
    w=np.ones(len(y)); K=(A.shape[1]-1)//2; R=np.diag(np.r_[0,np.repeat(np.arange(1,K+1)**2,2)]*lam)
    for _ in range(6): c=np.linalg.lstsq(np.vstack([A*w[:,None],R]),np.r_[y*w,np.zeros(len(R))],rcond=None)[0]; z=(y-A@c)/s0; w=1/np.sqrt(1+z*z/2)
    return c,np.log1p(((y-A@c)/s0)**2/2).sum()
def clock(S,plate,tg,verbose=True,types=('M','RRAB','RRC','HADS')):
    out={}; lim=float(json.load(open(S+'/show/plates.json'))[plate][4])
    for v in json.load(open(S+'/show/vars.json')):
        if plate not in v['plates'] or v['type'] not in types: continue
        K,pad,_,ta=CFG[v['type']]; r,own=load(S,v['name'],plate);
        if not own:
            if verbose: print('  ',v['name'],v['type'],'not measured on the plate');
            continue
        o=own[0]; m0=float(o['magcal_magdep']) if o['magcal_magdep'] else None; l0=float(o['limiting_mag_local'] or lim)
        if m0 is None and v['type']!='M': continue
        t=arr(r,'date_jd'); m=arr(r,'magcal_magdep'); e=arr(r,'magcal_local_rms'); dt=arr(r,'time_accuracy_days'); g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=ta)&(t>tg[0]-pad)&(t<tg[-1]+pad)
        # drop gross outliers relative to catalogued range
        g&=(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5)
        if g.sum()<40:
            if verbose: print('  ',v['name'],v['type'],'too few template points',g.sum());
            continue
        tt,mm=t[g],m[g]; tc=.5*(tg[0]+tg[-1]); base=np.ptp(tt); P0=v['P']; f0=1/P0; span=.02 if v['type']=='M' else 4e-5
        fs=f0*(1+np.arange(-span,span,.12/base/f0)); cs=[rob(design((tt-tc)*f,min(K,2)),mm,.4 if v['type']=='M' else .2)[1] for f in fs]; f=fs[int(np.argmin(cs))]
        fs=f+np.linspace(-1,1,21)*.12/base; cs=[rob(design((tt-tc)*q,K),mm,.4 if v['type']=='M' else .2)[1] for q in fs]; f=fs[int(np.argmin(cs))]
        A=design((tt-tc)*f,K); c,_=rob(A,mm); res=mm-A@c; sd=max(1.4826*np.median(abs(res-np.median(res))),.1); G=design(np.linspace(0,1,400,endpoint=False),K)@c; G=np.clip(G,v['max']-1,v['max']+v['amp']+1); amp=np.ptp(G); red=np.std(mm)
        if amp<2*sd:
            if verbose: print('  ',v['name'],v['type'],f'template too weak: amp {amp:.2f} scatter {sd:.2f}');
            continue
        ph=((tg-tc)*f)%1; L=G[(ph*400).astype(int)%400]
        if m0 is not None: l=.93*np.exp(-.5*((m0-L)/sd)**2)/sd/2.507+.07/6
        else:
            from scipy.stats import norm; l=.93*norm.cdf((L-l0)/np.hypot(sd,.4))+.07
        out[v['name']]=(np.log(l),v['type']);
        if verbose: print('  ',v['name'],v['type'],f'P {1/f:.6f} d amp {amp:.2f} scatter {sd:.2f} n {g.sum()}; on plate',m0 if m0 is not None else f'>{l0}',f'; fraction of times within 2 sigma {np.mean(abs(L-(m0 if m0 is not None else l0))<2*sd):.2f}')
    return out
