"""Design check: asteroids predicted on DSS images at the header time, against detections that match no Gaia star. Prints along- and across-track offsets, trail length and angle.
usage: dsstrail.py DIR FIT.json AST_log.npz"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np
S=bdpaths.DATA; import astprop as A
from astropy.time import Time; from astropy.coordinates import EarthLocation,get_body_barycentric,GCRS; import astropy.units as u
from scipy.spatial import cKDTree
D,fit,ast=map(bdpaths.root,sys.argv[1:4]); _a=sys.argv; sys.argv=['x',D]; import dssfit as DF; F=DF.F
R={r['id']:r for r in json.load(open(fit)) if 't' in r}; Z=np.load(ast); H=Z['hits']; ids=Z['ids'].tolist(); names=Z['names']
SITE={'P':EarthLocation.from_geodetic(-116.863,33.356,1712),'S':EarthLocation.from_geodetic(149.066,-31.277,1164)}
def earth(jd,site):
    """heliocentric position of the observer (AU), jd in UT"""
    t=Time(jd,format='jd',scale='utc'); e=(get_body_barycentric('earth',t,ephemeris='builtin').xyz-get_body_barycentric('sun',t,ephemeris='builtin').xyz).to('au').value; g=SITE[site].get_gcrs_posvel(t)[0].xyz.to('au').value; return (e+g).T,t.tdb.jd
def ephem(h,jd,site):
    """directions of one kept state h=[..,jd,V,r,v] carried to times jd (UT): two-body acceleration only, over a day at most"""
    E,tt=earth(jd,site); dt=(tt-h[2])[:,None]; r=h[4:7]; v=h[7:10]; a=-A.K2*r/(r@r)**1.5; q=r+v*dt+.5*a*dt**2-(A.K2*(v/(r@r)**1.5-3*r*(r@v)/(r@r)**2.5))*dt**3/6; w=v+a*dt; d,_=A.astrometric(q,w,E); return np.degrees(np.arctan2(d[:,1],d[:,0]))%360,np.degrees(np.arcsin(d[:,2]))
if __name__=='__main__':
    print('image survey date            asteroid          V  rate"/h  exp  L" | det: along" across" (min) | len" pred_len" dPA')
    for n,k in enumerate(ids):
        r=R[k]; m=re.match(r'(\d{4}-\d\d-\d\d)T(\d+):(\d+)',r['DATE-OBS']);
        if not m: continue
        j0=Time(m[1]).jd+int(m[2])/24; mm=int(m[3]); T=[j0+mm/1440.+r['EXPOSURE']/2880.,j0+mm/2400.+r['EXPOSURE']/2880.]; site='S' if r['SURVEY'].startswith('SERC') else 'P'
        h=H[(H[:,0]==n)]; z=np.load(f'{D}/det/{k}.npz'); G=DF.stars(k); s=F.Fit(D,k); q=s.run(s.order(7)); c0=(s.r0,s.d0); x=np.c_[z['x'],z['y']]; nb=len(F.powers(q['order'])); pos=F.poly((x-s.x0)/s.h,q['order'])@q['B'][:nb]      # every detection on the refitted system
        st=cKDTree(s.at(q['t'])).query(pos)[0]; free=(st>3.5); half=np.abs(pos).max(0)
        for i in np.unique(h[:,1]):
            g=h[h[:,1]==i]; g=g[np.argmin(abs(g[:,2]-T[0]))]
            if abs(g[2]-T[0])>1.6: continue
            tt=np.array([T[0]-1/48.,T[0],T[0]+1/48.]); ra,de=ephem(g,tt,site); p=F.tan(ra,de,*c0); mu=(p[2]-p[0]); rate=np.hypot(*mu); e=mu/rate; L=rate*r['EXPOSURE']/60
            if (abs(p[1])>half).any() or g[3]>18.7: continue
            d=pos[free]-p[1]; al,ac=d@e,d@np.array([-e[1],e[0]]); a=z['a'][free]*1.7*np.sqrt(12); b=z['b'][free]*1.7*np.sqrt(12); o=np.where((abs(ac)<8)&(abs(al)<90))[0]; o=o[np.argsort(-z['ft'][free][o])][:3]
            J=(pos[1]-pos[0])/1.; txt=[]
            for w in o:
                th=z['th'][free][w]; px=np.array([z['x'][free][w],z['y'][free][w]]); v=np.array([np.cos(th),np.sin(th)]); pp=F.poly((np.array([px-3*v,px+3*v])-s.x0)/s.h,q['order'])@q['B'][:nb]; dv=pp[1]-pp[0]; ang=np.degrees(np.arccos(min(1,abs(dv@e)/np.hypot(*dv)))); txt.append('%+6.1f %+5.1f (%+.0f) L %.0f/%.0f b %.0f dPA %.0f f %.0f'%(al[w],ac[w],al[w]/rate*60,a[w],L,b[w],ang,z['ft'][free][w]))
            print(k,r['SURVEY'],r['DATE-OBS'],'%-18s %.1f %5.1f %3.0f %3.0f'%(names[int(i)][:18],g[3],rate,r['EXPOSURE'],L),'|',' ; '.join(txt),'| hh.hh shift %+.0f min'%((T[1]-T[0])*1440))
