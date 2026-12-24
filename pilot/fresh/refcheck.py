"""Predicted asteroid positions (as used in the match) against JPL Horizons for the same site and time."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,io,json,contextlib,subprocess,re,numpy as np
S=bdpaths.arg(); P=json.load(open(S+'/show/plates.json')); W={'i30090':('14.0',['360','133','150']),'rh05820':('13.7',['19','233','201']),'mc35264':('15.5',['24','90','800'])}
from astropy.time import Time
for p,(vl,ids) in W.items():
    ns={'__file__':__file__}; sys.argv=['x',S,p,vl]
    with contextlib.redirect_stdout(io.StringIO()): exec(open(bdpaths.code('astmatch.py')).read().split('# candidate instants')[0],ns)
    t=Time(P[p][2].rstrip('Z')).jd; k=int((t-ns['tg'][0])/.125); t=ns['tg'][k]
    for n in ids:
        i=[j for j,x in enumerate(ns['N']) if x.split()[0]==n][0]; a=['curl','-s','-m','40','-G','https://ssd.jpl.nasa.gov/api/horizons.api']
        for q in ('format=text',"COMMAND='%s;'"%n,"CENTER='coord@399'","COORD_TYPE='GEODETIC'","SITE_COORD='-71.3,42.4,0.05'","EPHEM_TYPE='OBSERVER'","TLIST='%.6f'"%t,"QUANTITIES='1,9'","ANG_FORMAT='DEG'","TIME_TYPE='UT'","EXTRA_PREC='YES'"): a+=['--data-urlencode',q]
        q=subprocess.run(a,capture_output=True,text=True).stdout
        z=[float(x) for x in q.split('$$SOE')[1].split('$$EOE')[0].split() if re.match(r'^-?\d+\.\d{3,}$',x)]; x,y=ns['tan'](z[0],z[1]); print(p,ns['N'][i],'mine-JPL %.2f %.2f arcsec'%(ns['PX'][i,k]-x,ns['PY'][i,k]-y),'V %.2f %.2f'%(ns['PV'][i,k],z[2]))
