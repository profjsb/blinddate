"""Does the 1926 shift survive the 6-mag brightness limit? Same code as platecurves.py (mfshift2.one, ebshift.one unchanged), but every measurement on a plate whose local limit is more than 6 mag fainter than the star is dropped first, both from the plates under test and from the light curves.
usage: shiftlimit.py rr|eb"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import sys,json,types,csv,numpy as np
S=bdpaths.DATA; ME=bdpaths.WORK+'/shift'; K=sys.argv[1]
from concurrent.futures import ProcessPoolExecutor
if K=='rr': import mfshift2 as M
else: import ebshift as M
D=6.; f=lambda v:float(v) if v not in('',None) else np.nan
def thin(r):
    """drop rows with the star more than D mag above the local limit"""
    r=list(r); m=np.array([f(x['magcal_magdep']) for x in r]); l=np.array([f(x['limiting_mag_local']) for x in r]); g=np.isfinite(m)
    if not g.any(): return r
    return [x for x,k in zip(r,~(l-np.median(m[g])>D)) if k]
if K=='rr':
    M.csv=types.SimpleNamespace(DictReader=lambda h:thin(csv.DictReader(h))); k0=M.keep0
    def keep(S_,v_,drop=None):
        t,m=k0(S_,v_,drop); r=list(csv.DictReader(json.load(open(f"{S_}/show/lc/{v_['name'].replace(' ','_').replace('/','_')}.json")))); r=[x for x in r if x['date_jd']]; ok={round(float(x['date_jd']),5) for x in thin(r)}; a={round(float(x['date_jd']),5) for x in r}
        g=np.array([not(round(q,5) in a and round(q,5) not in ok) for q in t],bool); return t[g],m[g]
    M.keep0=keep
else: c0=M.eb.curve; M.eb.curve=lambda n:thin(c0(n))
if __name__=='__main__':
    J={}
    for r in('rnd','tb','.'):
        R=f'{S}/{r}'
        for v in json.load(open(f"{R}/show/{'vars' if K=='rr' else 'ebvars'}.json")):
            if K=='eb' or v['type'] in('RRAB','RRC','HADS'): J[v['name']]=(R,v) if K=='rr' else v
    O=[x for v in ([None] if 0 else J.values()) for x in M.one(v)] if '-1' in sys.argv else [x for o in map(M.one,J.values()) for x in o]
    H=np.asarray(M.H); s=int(np.argmin(abs(H-6.51))); z=int(np.argmin(abs(H)))
    for g,(n,_) in enumerate(M.GR):
        q=[x for x in O if x[0]==g]; P={}; L=np.sum([x[4] for x in q],0)
        for x in q: P.setdefault(x[1],[]).append(np.array(x[4]))
        d=[float(np.sum(l,0)[s]-np.sum(l,0)[z]) for l in P.values() if len(l)>=3]; print('%s %-10s %3d plates %4d measurements, peak %+.2f h | 3+ stars %3d: +6.51 by >2: %d, 0 by >2: %d, undecided %d'%(K,n,len(P),len(q),H[int(np.argmax(L))],len(d),sum(a>2 for a in d),sum(a<-2 for a in d),sum(abs(a)<=2 for a in d)))
