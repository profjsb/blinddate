"""Shift curve of every single plate, 1925-1929: same stars, light curves and likelihood as mfshift2.py (RR Lyrae and delta Scuti) and ebshift.py (eclipsing binaries), whose one() is imported unchanged.
usage: platecurves.py rr|eb"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import sys,json,time,numpy as np
S=bdpaths.DATA; ME=bdpaths.WORK+'/shift'; K=sys.argv[1] if len(sys.argv)>1 else 'rr'
from concurrent.futures import ProcessPoolExecutor
if K=='rr': import mfshift2 as M
else: import ebshift as M
if __name__=='__main__':
    t0=time.time(); J={}
    for r in('rnd','tb','.'):
        R=f'{S}/{r}'
        for v in json.load(open(f"{R}/show/{'vars' if K=='rr' else 'ebvars'}.json")):
            if K=='eb' or v['type'] in('RRAB','RRC','HADS'): J[v['name']]=(R,v) if K=='rr' else v
    with ProcessPoolExecutor(4) as ex: O=[x for o in ex.map(M.one,J.values(),chunksize=3) for x in o]
    P={}
    for x in O: q=P.setdefault(x[1],dict(g=M.GR[x[0]][0],star=[],L=0)); q['star'].append(x[2]); q['L']=q['L']+np.array(x[4])
    for g,_ in M.GR: s=[q for q in P.values() if q['g']==g]; print(K,g,len(s),'plates',sum(len(q['star']) for q in s),'measurements',len({a for q in s for a in q['star']}),'stars')
    json.dump(dict(H=np.asarray(M.H).tolist(),P={p:dict(g=q['g'],n=len(q['star']),L=np.round(q['L'],3).tolist()) for p,q in P.items()}),open(f'{ME}/{K}.json','w')); print('%.0f s'%(time.time()-t0))
