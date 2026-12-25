"""Where the Moon was, and how much it brightened the sky at a given place on it. Geocentric Moon and Sun from ERFA (moon98, epv00; good to a few
arcsec), moved to the observing site; brightening from Krisciunas & Schaefer (1991, PASP 103, 1033), used as an index, not as photometry of blue plates."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import numpy as np,erfa
SITES={'N':(42.38,-71.13),'A':(-16.38,-71.55),'B':(-29.04,26.40)}; RE=6378.137/149597870.7; G=None      # Cambridge, Arequipa, Bloemfontein
unit=lambda ra,de:np.stack([np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))],-1)
def grid():
    global G
    if G is None:
        t=np.arange(2408000.,2449000.,1/12); m=erfa.moon98(t,0.)['p']; s=-erfa.epv00(t,0.)[0]['p']; G=(t[0],1/12,m,s)
    return G
def ephem(jd):
    """cubic interpolation of Moon and Sun vectors (au)"""
    t0,h,m,s=grid(); u=(jd-t0)/h; k=np.clip(u.astype(int),1,len(m)-3); f=(u-k)[...,None]; w=(-f*(f-1)*(f-2)/6,(f+1)*(f-1)*(f-2)/2,-(f+1)*f*(f-2)/2,(f+1)*f*(f-1)/6)
    return [sum(w[i]*a[k-1+i] for i in range(4)) for a in(m,s)]
def state(jd,ra,de,site):
    """jd array; ra,de scalars or arrays; site letter or arrays of lat,lon. Coordinates J2000 (field) against the equator of date for altitudes: under 1 deg of error"""
    la,lo=SITES[site] if isinstance(site,str) else site; m,s=ephem(jd); lst=280.46061837+360.98564736629*(jd-2451545)+lo; P=RE*unit(lst,np.broadcast_to(la,jd.shape)); z=P/RE; f=unit(np.broadcast_to(ra,jd.shape),np.broadcast_to(de,jd.shape))
    mt=m-P; dm=np.linalg.norm(mt,axis=-1); mt=mt/dm[...,None]; su=s/np.linalg.norm(s,axis=-1)[...,None]; alt=lambda v:np.degrees(np.arcsin(np.clip((v*z).sum(-1),-1,1))); sep=np.degrees(np.arccos(np.clip((mt*f).sum(-1),-1,1))); pa=180-np.degrees(np.arccos(np.clip((mt*su).sum(-1),-1,1)))
    r=dict(alt=alt(f),sun=alt(su),malt=alt(mt),sep=sep,pa=pa,ill=(1+np.cos(np.radians(pa)))/2); k=.172; X=lambda a:1/np.sqrt(1-.96*np.cos(np.radians(a))**2); I=10**(-.4*(3.84+.026*pa+4e-9*pa**4)); q=np.maximum(sep,1.); fr=10**5.36*(1.06+np.cos(np.radians(q))**2)+10**(6.15-q/40)+np.where(q<10,6.2e7/q**2,0)
    B=fr*I*10**(-.4*k*X(r['malt']))*(1-10**(-.4*k*X(np.maximum(r['alt'],5)))); B=np.where(r['malt']>0,B,0); r['dV']=2.5*np.log10(1+B/79.); return r      # magnitudes of sky brightening over a dark sky of 79 nL
