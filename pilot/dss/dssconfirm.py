"""Further cutouts from flagged plates: four 30' images 1.6 deg from the plate centre, same survey request, kept only if the header names the same plate. usage: dssconfirm.py DIR FIT.json ID [ID ...]"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,os,json,numpy as np
D0,fit,ids=bdpaths.root(sys.argv[1]),bdpaths.root(sys.argv[2]),sys.argv[3:]; R={r['id']:r for r in json.load(open(fit))}; sys.argv=['x',D0,'1','1']; import dssget as G
from astropy.coordinates import SkyCoord; import astropy.units as u; from concurrent.futures import ThreadPoolExecutor
Q=[]
for n,i in enumerate(ids):
    r=R[i]; c=SkyCoord(r['PLATERA'],r['PLATEDEC'],unit='deg')
    for j,pa in enumerate((45,135,225,315)): p=c.directional_offset_by(pa*u.deg,1.6*u.deg); Q.append((f'{int(i[-6:])}{j}'.zfill(8),round(p.ra.deg,4),round(p.dec.deg,4),i))
def go(q):
    k,a,b,i=q; w=R[i]; o=f'{G.D}/img/{k}.fits'; sv='poss1_red' if w['SURVEY']=='POSSI-E' else 'phase2_gsc1'
    if not os.path.exists(f'{G.D}/det/{k}.npz'):
        for n in range(3):
            G.curl(o,['-G','https://archive.stsci.edu/cgi-bin/dss_search','-d','v='+sv,'-d',f'r={a}','-d',f'd={b}','-d','e=J2000&h=30&w=30&f=fits&c=none&fov=NONE&v3='],90)
            if os.path.exists(o) and open(o,'rb').read(6)==b'SIMPLE': break
        else: return k,i,'no image'
    g=G.gaia((k,a,b)); 
    with G.L: G.detect(k,o)
    h=json.loads(str(np.load(f'{G.D}/det/{k}.npz')['hdr'])); same=h.get('PLATEID')==w['PLATEID']
    if not same: os.rename(f'{G.D}/det/{k}.npz',f'{G.D}/det/{k}.other')
    return k,i,w['REGION'],'same plate' if same else 'other plate '+str(h.get('PLATEID')),g
with ThreadPoolExecutor(6) as ex:
    for x in ex.map(go,Q): print(*x)
