"""PROTOCOL-review2.md, check 7: night, sidereal start and exposure length read from the logbook scans (pilot/results/mf/logbook/audit.csv, saved before this was run) against
DASCH, and the mid-exposure they give at Arequipa against our corrected time. The evening is the local date (UT minus 4.77 h) at the start of the night. usage: r2log.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,warnings,numpy as np; warnings.simplefilter('ignore')
from astropy.time import Time; from scipy.stats import beta
R=bdpaths.RESULTS+'/mf/'; C={}
for r in csv.DictReader(open(R+'mf1926_corrected_times.csv')): C.setdefault(r['plate'],[]).append(r)
gm=lambda t:280.46061837+360.98564736629*(t-2451545); w=lambda d:(d+720)%1440-720; T={}
for q in csv.DictReader(open(R+'logbook/audit.csv')):
    r=C[q['plate']][int(q['exposure'])-1]; h,m,s=map(int,q['start_sidereal'].split(':')); lb=h*60+m+s/60; x=float(r['exptime_min']); L=float(q['exposure_min']); mid=Time(r['logged_mid_ut']).jd; cor=Time(r['corrected_mid_ut']).jd if r['corrected_mid_ut'] else np.nan
    ds=w(((gm(mid-x/2880)+26.4042)%360)*4-lb); night=Time(np.floor(cor-71.55/360-.0)+0,format='jd').iso[:10]; t=cor-x/2880; t+=w(lb-((gm(t)-71.55)%360)*4)/1440/1.0027379; dm=(t+L/2880-cor)*1440
    a=(night==q['evening'],abs(ds)<=1,abs(L-x)<=1); T.setdefault(q['group'],[]).append((all(a),abs(ds),dm)); 
    if not all(a): print('  differs:',q['plate'],q['exposure'],'logbook',q['evening'],q['start_sidereal'],L,'min | DASCH night',night,'start off by %.1f min'%ds,'length',x)
for g,v in T.items(): n=len(v); k=sum(a[0] for a in v); print(f'{g}: {k} of {n} agree in all three ({100*beta.ppf(.025,k,n-k+1):.0f}-{100*(beta.ppf(.975,k+1,n-k) if k<n else 1):.0f}%); start within {max(a[1] for a in v if a[0]):.2f} min; mid-exposure from the logbook minus ours: largest {max(abs(a[2]) for a in v if a[0]):.2f} min')
