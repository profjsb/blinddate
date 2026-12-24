import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,io,contextlib,collections,numpy as np
S=bdpaths.DATA; R=S+'/rnd'; import varclock as vc
from concurrent.futures import ProcessPoolExecutor
W=json.load(open(R+'/show/win.json'))
def go(p):
    b=io.StringIO()
    with contextlib.redirect_stdout(b): vc.clock(R,p,np.arange(W[p]['jd0'],W[p]['jd1'],.25))
    c=collections.Counter()
    for l in b.getvalue().split('\n'):
        if l.strip(): c['not on plate' if 'not measured' in l else 'few points' if 'too few' in l else 'weak' if 'too weak' in l else 'used']+=1
    return p,dict(c),[l.strip() for l in b.getvalue().split('\n') if 'too' in l][:3]
if __name__=='__main__':
    T=collections.Counter()
    with ProcessPoolExecutor(8) as ex:
        for p,c,e in ex.map(go,W): T.update(c); print(p,c,e[:2])
    print(T)
