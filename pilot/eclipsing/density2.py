"""Correct the variable-star part of dens/density.json: delta Scuti from complete lists (the first download hit the 400,000-row cap), and eclipsing binaries of every type (EA, EB, EW) with a swing of at least 0.5 mag. Other curves are left as they are. usage: density2.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,glob,shutil,os,numpy as np
from astropy.coordinates import SkyCoord
S=bdpaths.DATA; D=S+'/dens/density.json'
if not os.path.exists(S+'/dens/density_v1.json'): shutil.copy(D,S+'/dens/density_v1.json')
d=json.load(open(S+'/dens/density_v1.json')); M=d['M']
def sep(ra,de,a,b): return np.degrees(np.arccos(np.clip(np.sin(np.radians(de))*np.sin(np.radians(b))+np.cos(np.radians(de))*np.cos(np.radians(b))*np.cos(np.radians(ra-a)),-1,1)))
def rows(files,amp,cols):
    """cols = positions of type,max,min,l_min,f_min,period(None = already required),ra,dec"""
    seen=set(); L=[]
    for o in files:
        for l in open(o,errors='ignore'):
            if not l.lstrip()[:1].isdigit(): continue
            f=[x.strip() for x in l.rstrip('\n').split('\t')]
            if len(f)<=cols[-1] or f[0] in seen: continue
            try: mx=float(f[cols[1]]); ra=float(f[cols[6]]); de=float(f[cols[7]]); mn=float(f[cols[2]]); a=mn if f[cols[4]]=='Y' or f[cols[3]]=='Y' else mn-mx
            except ValueError: continue
            if a<amp or (cols[5] is not None and not f[cols[5]]): continue
            seen.add(f[0]); L.append((mx,ra,de))
    L=np.array(L); k=(L[:,2]<-55)&((sep(L[:,1],L[:,2],80.9,-69.8)<9)|(sep(L[:,1],L[:,2],13.2,-72.8)<6)); return L[~k]
A=(1,2,3,4,5,None,6,7); E=(2,3,4,5,6,7,8,9); ALL=S+'/eb/all/'; sky=4*np.pi*(180/np.pi)**2; mcA=2*np.pi*(180/np.pi)**2*(2-np.cos(np.radians(9))-np.cos(np.radians(6))); fa=np.sin(np.radians(15))
def dens(L):
    b=abs(SkyCoord(L[:,1],L[:,2],unit='deg').galactic.b.deg); lo=b<15; return {'all':[float((L[:,0]<m).sum()/(sky-mcA)) for m in M],'plane':[float(((L[:,0]<m)&lo).sum()/sky/fa) for m in M],'halo':[float(((L[:,0]<m)&~lo).sum()/(sky*(1-fa)-mcA)) for m in M]}
old=d['var']; ds=dens(np.concatenate([rows(sorted(glob.glob(ALL+'DSCT_*.tsv')),.1,A),rows([S+'/dens/v_HADS.tsv',S+'/dens/v_SXPHE.tsv'],.1,E)])); chk=dens(rows([S+'/dens/v_EA.tsv'],0,E))
eb=dens(np.concatenate([rows([S+'/dens/v_EA.tsv'],.5,E),rows(sorted(glob.glob(ALL+'EB_*.tsv'))+sorted(glob.glob(ALL+'EW_*.tsv')),.5,A)]))
i=M.index(14); print('check, EA as first counted: old %.4f new code %.4f'%(old['Detached eclipsing']['halo'][i],chk['halo'][i])); print('delta Scuti at 14, halo/plane: old %.4f %.4f new %.4f %.4f'%(old['δ Scuti']['halo'][i],old['δ Scuti']['plane'][i],ds['halo'][i],ds['plane'][i]))
old['δ Scuti']=ds; old['Eclipsing']=eb; old.pop('Detached eclipsing'); json.dump(d,open(D,'w'))
for m in (12,14,16): j=M.index(m); print(m,{k:(round(v['halo'][j],3),round(v['plane'][j],3)) for k,v in old.items()})
