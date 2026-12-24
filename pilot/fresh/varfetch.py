"""DASCH light curves (ATLAS refcat) of catalogued large-amplitude variables that fall on the three showcase plates.
Rule: VSX type M, RRAB, RRC, HADS, EA; amplitude >= 0.5 mag; mean magnitude 1 mag above the plate limit; brightest 12 per class."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,subprocess,csv,os,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); P=json.load(open(S+'/show/plates.json')); HALF={'mc35264':(3.0,2.3),'i30090':(4.0,5.0),'rh05820':(5.9,5.9)}; B='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/'
os.makedirs(S+'/show/lc',exist_ok=True); C={}
for k in('M','RRAB','RRC','HADS','EA'):
    for l in open(f'{S}/dens/v_{k}.tsv',errors='ignore'):
        if not l.lstrip()[:1].isdigit(): continue
        f=[x.strip() for x in l.rstrip('\n').split('\t')]
        try: mx=float(f[3]); ra=float(f[8]); de=float(f[9]); mn=float(f[4]); a=mn if f[6]=='Y' else mn-mx; per=float(f[7])
        except ValueError: continue
        if a<.5: continue
        on=[p for p,v in P.items() if abs((ra-v[0])*np.cos(np.radians(de)))<HALF[p][0] and abs(de-v[1])<HALF[p][1] and mx+a/2*(k!='M')<float(v[4])-1]
        for p in on: C.setdefault((p,k),[]).append((mx,f[1],ra,de,per,a))
W={}
for (p,k),L in C.items():
    L.sort(); print(p,k,len(L),[x[1] for x in L[:6]])
    for x in L[:12]: W.setdefault(x[1],dict(name=x[1],type=k,ra=x[2],dec=x[3],P=x[4],amp=x[5],max=x[0],plates=[]))['plates'].append(p)
def post(u,d,o):
    for k in range(7):
        try:
            r=json.load(open(o))
            if isinstance(r,list): return r
        except Exception: pass
        subprocess.run(['curl','-s','-m','50','-X','POST',B+u,'-H','content-type: application/json','-d',json.dumps(d),'-o',o]); time.sleep(.5+2*k)
    return None
def go(v):
    t=v['name'].replace(' ','_').replace('/','_'); q=post('querycat',dict(refcat='atlas',ra_deg=v['ra'],dec_deg=v['dec'],radius_arcsec=8),f'{S}/show/lc/{t}.cat')
    if not q or len(q)<2: return v['name'],'nocat'
    c=min(csv.DictReader(q),key=lambda r:float(r['dra_asec'] or 9)**2+float(r['ddec_asec'] or 9)**2-.5*float(r['num_matches'] or 0)/100); v['ref']=c['ref_number']; v['color']=c['color']
    r=post('lightcurve',dict(refcat='atlas',ref_number=int(c['ref_number']),gsc_bin_index=int(c['gsc_bin_index'])),f'{S}/show/lc/{t}.json'); v['n']=len(r)-1 if r else 0; return v['name'],v['type'],v['n']
with ThreadPoolExecutor(3) as ex: print(list(ex.map(go,W.values())))
json.dump(list(W.values()),open(S+'/show/vars.json','w'),indent=0)
