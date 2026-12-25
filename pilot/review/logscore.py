"""Compare start times read from the logbook scans (pilot/results/mf/logbook/readings.csv: the 35 plates of the jacket draw and all ten of December 1926) with DASCH's logged times.
DASCH's start, turned back into sidereal time at Bloemfontein's longitude, should equal the logbook's if only the longitude is wrong. usage: logscore.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import csv,warnings; warnings.simplefilter('ignore')
from astropy.time import Time; from scipy.stats import beta
R=bdpaths.RESULTS+'/mf/'; C={}
for r in csv.DictReader(open(R+'mf1926_corrected_times.csv')): C.setdefault(r['plate'],r)      # first exposure
Q=list(csv.DictReader(open(R+'logbook/readings.csv')))
for name,g in(('35 random plates',[q for q in Q if int(q['plate'][2:])<10993]),('ten of December 1926',[q for q in Q if int(q['plate'][2:])>=10993])):
    k=0; w=0
    for q in g:
        r=C[q['plate']]; t=Time(r['logged_mid_ut']).jd-float(r['exptime_min'])/2880; st=((280.46061837+360.98564736629*(t-2451545)+26.4042)%360)*4; h,m,s=map(int,q['start_sidereal'].split(':')); d=(st-(h*60+m+s/60)+720)%1440-720; ok=abs(d)<.6; k+=ok; w=max(w,abs(d)) if ok else w
        if not ok: print('  ',q['plate'],'logbook',q['start_sidereal'],'DASCH %02d:%04.1f'%(st//60,st%60),'difference %.1f min'%d)
    n=len(g); print(name+': %d of %d agree (%.0f-100%%), largest difference among them %.2f min'%(k,n,100*beta.ppf(.025,k,n-k+1),w))
