"""Variable clock with long phase tracking: RR Lyrae and HADS phases come from phasetrack.py (all blue DASCH plates of the star, period changes followed); a star that cannot be tracked,
and every Mira, falls back to the local fit of varclock2.py. Same filter step, same likelihood. usage: varclock3.clock(S,plate,tgrid,lam)"""
import json,re,numpy as np, varclock2 as vc, phasetrack as pt
from astropy.time import Time
def clock(S,plate,tg,lam=430.,verbose=True):
    out={k:v for k,v in vc.clock(S,plate,tg,lam=lam,verbose=False).items()}; P=json.load(open(S+'/show/plates.json'))[plate]; tl=Time(P[2].rstrip('Z')).jd
    for v in json.load(open(S+'/show/vars.json')):
        if plate not in v['plates'] or v['type']=='M': continue
        _,own=vc.load(S,v['name'],plate)
        if not own or not own[0]['magcal_magdep']: continue
        T=pt.track(S,v,drop=plate,around=(tl,.5),use_gaia=False)
        if T is None: continue
        q=vc.swing(S,v,lam) if lam>500 else 1.; sd=T.sd if lam<=500 else np.hypot(T.sd,.1); G=T.G if lam<=500 else T.G.mean()+.1+q*(T.G-T.G.mean())
        if np.ptp(G)<2*sd: continue
        m0=float(own[0]['magcal_magdep']); ph,er=T.phase(tg); er=np.hypot(er,.015); n=len(G); base=np.exp(-.5*((m0-G)/sd)**2)/sd/2.507; F=np.fft.rfft(base); lv=np.clip((er/.02).astype(int),1,20); l=np.empty(len(tg)); k=np.fft.rfftfreq(n,1/n)
        for u in np.unique(lv): b=np.fft.irfft(F*np.exp(-2*(np.pi*k*u*.02)**2),n); w=lv==u; l[w]=np.interp(ph[w],np.arange(n+1)/n,np.r_[b,b[0]])
        out[v['name']]=(np.log(.93*np.maximum(l,0)+.07/6),v['type'])
        if verbose: print(v['name'],T.nb,len(T.t),'phase error %.3f'%np.median(er),'scatter %.2f'%sd)
    return out
