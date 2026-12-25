"""Compare the jacket readings (DATA/jk/readings.csv, made before this script was run) with DASCH's log and with the corrected times. usage: jkscore.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,numpy as np
from astropy.time import Time; from astropy.coordinates import SkyCoord,FK5; import astropy.units as u
from scipy.stats import beta
C={}
for r in csv.DictReader(open(bdpaths.RESULTS+'/mf/mf1926_corrected_times.csv')): C.setdefault(r['plate'],[]).append(r)
n=k=0; bad=[]
for q in csv.DictReader(open(bdpaths.DATA+'/jk/readings.csv')):
    L=C[q['plate']]; r=L[0]; t=Time(r['corrected_mid_ut'] or r['logged_mid_ut']).jd-(0 if not r['corrected_mid_ut'] else 0); mid=Time(r['logged_mid_ut']).jd; loc=lambda x:Time(np.floor(x-71.5/360-.0)+.0,format='jd').iso[:10]        # date of the evening: nights run from local noon
    eve=loc(t) if r['corrected_mid_ut'] else '?'; logged_eve=Time(np.floor(mid+26.4/360),format='jd').iso[:10]
    date=q['night_start']==eve if q['night_start'] else None; ex=abs(float(r['exptime_min'])-float(q['exposure_min']))<.6
    c=SkyCoord((int(q['ra_h'])+int(q['ra_m'])/60)*15*u.deg,float(q['dec'])*u.deg,frame=FK5(equinox='J1900')); sep=min(c.transform_to(FK5(equinox='J2000')).separation(SkyCoord(float(x['ra'])*u.deg,float(x['dec'])*u.deg,frame=FK5(equinox='J2000'))).deg for x in L) if r['ra'] else np.nan
    ok=bool(date) and ex and sep<2; n+=1; k+=ok
    print(q['plate'],'jacket',q['night_start'] or 'none','| corrected evening',eve,'logged as Bloemfontein',logged_eve,'| exposure',q['exposure_min'],r['exptime_min'],'| %.1f deg'%sep,'| exposures',len(L),'| OK' if ok else '| *** '+q['note'])
    if q['julian_date']: j=float(q['julian_date']); print('     Julian date on the jacket minus logged mid-exposure %+.2f h, minus corrected %+.2f h; half the exposure is %.2f h'%((j-mid)*24,(j-t)*24,float(r['exptime_min'])/120))
    if not ok: bad.append(q['plate'])
print(k,'of',n,'agree in night, exposure and position (%.0f-%.0f%%)'%(100*beta.ppf(.025,k,n-k+1),100*beta.ppf(.975,k+1,n-k)) ,'; others',bad)
