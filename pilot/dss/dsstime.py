"""Are POSS-I header times HH:MM or HH.hh? Uses the header's own hour angle: LST(UT) = RA(of date) + OBSHA. No asteroid or star-motion input. usage: dsstime.py OUT.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np
from astropy.time import Time; from astropy.coordinates import SkyCoord,FK5; import astropy.units as u
R=[r for r in json.load(open(bdpaths.root(sys.argv[1]))) if r.get('DATE-OBS')]; seen=set(); rows=[]
for r in R:
    if (r['SURVEY'],r['PLATEID']) in seen: continue
    seen.add((r['SURVEY'],r['PLATEID'])); m=re.match(r'(\d+)-(\d+)-(\d+)T(\d+):(\d+)',r['DATE-OBS'])
    if not m or r.get('OBSHA') is None: continue
    y,mo,d,H,M=map(int,m.groups()); t=Time(f'{y}-{mo:02d}-{d:02d}',scale='utc'); lon=149.066 if r['SURVEY'].startswith('SERC') else -116.863
    c=SkyCoord(r['PLATERA'],r['PLATEDEC'],unit='deg',frame='fk5').transform_to(FK5(equinox=t)).ra.hour; f=lambda ut:((t.sidereal_time('mean','greenwich').hour+ut*1.00273791+lon/15-c-r['OBSHA']+12)%24-12)*60
    rows.append((r['SURVEY'],M,f(H+M/60),f(H+M/100),r['EXPOSURE']))
for s in sorted({x[0] for x in rows}):
    q=[x for x in rows if x[0]==s]; a=np.array([x[2:4] for x in q]); print(s,'plates',len(q),'minutes field above 59: %d'%sum(x[1]>59 for x in q),'| clock minus header hour angle (min): read as minutes median %+.1f scatter %.1f; read as hundredths median %+.1f scatter %.1f'%(np.median(a[:,0]),np.median(abs(a[:,0]-np.median(a[:,0]))),np.median(a[:,1]),np.median(abs(a[:,1]-np.median(a[:,1])))))
