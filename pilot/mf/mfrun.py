"""Frozen model on the MF comparison plates (per-plate jobs), then the comparisons fixed in PROTOCOL-mf.md. Usage: mfrun.py <root>"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
from mfvar import mod,f,S
R=bdpaths.root(sys.argv[1]); Q=json.load(open(R+'/fresh/sample.json'))
def job(q):
    from astropy.time import Time
    o=f"{R}/out_{q['plate']}.json"
    if os.path.exists(o): return json.load(open(o))
    d=f"{R}/fresh/{q['field']}"; L=[]
    for i in range(36):
        try: r=json.load(open(f"{d}/bar/tiles/{q['plate']}_{i}.json")); assert isinstance(r,list)
        except Exception: return None      # not downloaded yet
        L.append(sum(1 for x in csv.DictReader(r) if x['ref_number']) if r else 0)
    z=mod(d).fit(q['plate']); y=Time(q['date']).decimalyear
    if z: z.update(err=z['t']-y,s=1.7*max(z['formal'],z['jack']),stars=float(np.median(L)))
    else: z=dict(err=None,stars=float(np.median(L)))
    json.dump(z,open(o,'w')); return z
if __name__=='__main__':
    from scipy.stats import mannwhitneyu
    with ProcessPoolExecutor(8) as ex: Z=list(ex.map(job,Q))
    print('done',sum(z is not None for z in Z),'of',len(Z))
    for q,z in zip(Q,Z):
        if z: print('%-9s %-14s %-9s %s r %4.1f lim %.1f stars/tile %4.0f '%(q['plate'],q['field'],q['group'],q['date'][:4],q['r'],q['lim'],z['stars']),'err %+6.2f +- %.2f  sig %.2f"'%(z['err'],z['s'],z['sig']) if z['err'] is not None else 'no date')
    G={g:np.array([z['err'] for q,z in zip(Q,Z) if z and z['err'] is not None and q['group']==g]) for g in dict.fromkeys(q['group'] for q in Q)}
    zz={g:np.array([z['err']/z['s'] for q,z in zip(Q,Z) if z and z['err'] is not None and q['group']==g]) for g in G}
    for g in G:
        if len(G[g]): print('%-10s n %2d  median|e| %.2f  mean %+.2f  rms %.2f  >1.8yr %d  rms z %.2f'%(g,len(G[g]),np.median(abs(G[g])),G[g].mean(),np.sqrt((G[g]**2).mean()),(abs(G[g])>1.8).sum(),np.sqrt((zz[g]**2).mean())))
    if 'MF far' in G and min(map(len,G.values())): print('far>near p %.3f   MF far>other far p %.3f'%(mannwhitneyu(abs(G['MF far']),abs(G['MF near']),alternative='greater').pvalue,mannwhitneyu(abs(G['MF far']),abs(G['Other far']),alternative='greater').pvalue))
