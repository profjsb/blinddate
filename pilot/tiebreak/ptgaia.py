import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,numpy as np,collections; S=bdpaths.arg(); import phasetrack as pt
from concurrent.futures import ProcessPoolExecutor
V=[v for v in json.load(open(S+'/show/vars.json')) if v['type'] in('RRAB','RRC')]
def one(v):
    T=pt.track(S,v)
    if T is None:
        t,m=pt.data(S,v); return v['name'],v['type'],None,len(t),v['max'],v['amp']
    return v['name'],v['type'],T.gaia,len(T.t),T.sd,np.ptp(T.G)
if __name__=='__main__':
    with ProcessPoolExecutor(8) as ex: O=list(ex.map(one,V,chunksize=4))
    g=np.array([o[2] for o in O if o[2]],float); print('tracked with Gaia maximum',len(g)); 
    for lo,hi in((0,.05),(.05,.12),(.12,.25)): q=g[(g[:,1]>=lo)&(g[:,1]<hi)]; print('predicted error %.2f-%.2f: %d stars, median |miss| %.3f, within 0.1 %.0f%%'%(lo,hi,len(q),np.median(abs(q[:,0])) if len(q) else 0,100*np.mean(abs(q[:,0])<.1) if len(q) else 0))
    b=[o for o in O if o[2] is None]; n=np.array([o[3] for o in b]); print('not tracked',len(b),'plates per star median',np.median(n),'with <60 points',(n<60).sum(),'max mag median %.1f'%np.median([o[4] for o in b]))
