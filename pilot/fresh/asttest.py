"""Check the propagator against JPL Horizons a century back."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,subprocess,numpy as np,time,re
S=bdpaths.arg(); import astprop as A
E,N=A.elements(S,9.5); pick=[i for i,n in enumerate(N) if n.split()[0] in('18','19','201','221','360','133')]
from astropy.time import Time; from astropy.coordinates import get_body_barycentric
t0=time.time(); out=A.run((E[pick],np.arange(len(pick)),180.,0.,181.,30.,2416170.,2416171.,2.)); print('rows',len(out),round(time.time()-t0,1),'s')
for k,i in enumerate(pick):
    o=out[out[:,0]==k][0]; T=Time(o[1],format='jd',scale='tdb'); e=(get_body_barycentric('earth',T,ephemeris='builtin').xyz-get_body_barycentric('sun',T,ephemeris='builtin').xyz).to('au').value
    u,D=A.astrometric(o[None,2:5],o[None,5:8],e); ra=np.degrees(np.arctan2(u[0,1],u[0,0]))%360; de=np.degrees(np.arcsin(u[0,2])); n=N[i].split()[0]
    a=['curl','-s','-m','30','-G','https://ssd.jpl.nasa.gov/api/horizons.api']
    for q in ('format=text',"COMMAND='%s;'"%n,"CENTER='500@399'","EPHEM_TYPE='OBSERVER'","TLIST='%.6f'"%o[1],"QUANTITIES='1,9'","ANG_FORMAT='DEG'","TIME_TYPE='TT'","EXTRA_PREC='YES'"): a+=['--data-urlencode',q]
    q=subprocess.run(a,capture_output=True,text=True).stdout
    try: l=q.split('$$SOE')[1].split('$$EOE')[0].split(); z=[float(x) for x in l if re.match(r'^-?\d+\.\d{3,}$',x)]; print(N[i],'JPL',z[:3],'diff arcsec %.1f %.1f  V %.2f'%((ra-z[0])*3600*np.cos(np.radians(de)),(de-z[1])*3600,o[8]))
    except Exception as x: print(N[i],'horizons?',q[-300:])
