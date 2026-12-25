"""Observed over expected number of exposures by Moon state (expected: the same exposures spread evenly over the 29 nights around). usage: table.py"""
import moonlib as L,bdpaths,numpy as np
z=np.load(bdpaths.DATA+'/moon_habits.npz'); g=z['good']; n=g.sum(1,keepdims=True); W=g/n; ill,sep,ma,dV,lim,sca=(z[k] for k in('ill','sep','malt','dV','lim','sca')); el=(sca<=450)&(lim>=13)
night=np.unique(np.c_[np.floor(z['jd']-.5+z['site'].__eq__('B')*.3),(z['site']=='N')],axis=0,return_inverse=True)[1].ravel(); rg=np.random.default_rng(1)
def ratio(mask,sel):
    o=np.bincount(night[sel],(mask[:,14]&g[:,14])[sel],night.max()+1); e=np.bincount(night[sel],(mask*W).sum(1)[sel],night.max()+1); N=int(o.sum())
    b=[(lambda i:o[i].sum()/max(e[i].sum(),1e-9))(rg.integers(0,len(o),len(o))) for _ in range(60)]; return N,e.sum(),o.sum()/e.sum(),np.std(b)
up=ma>0
for nm,sel in(('all plates',np.ones(len(lim),bool)),('test-like plates (scale<=450, limit>=13)',el),('  of these, limit 15 or deeper',el&(lim>=15)),('  of these, limit 16 or deeper',el&(lim>=16))):
    print(f'\n{nm}: {sel.sum()} exposures. Observed/expected (count), Moon above the horizon'); print('illuminated   '+''.join(f'{a:>4d}-{b:<3d}deg       ' for a,b in((0,15),(15,30),(30,60),(60,90),(90,180))))
    for a,b in((0,.25),(.25,.5),(.5,.75),(.75,.9),(.9,1.01)): print(f'{a:.2f}-{min(b,1):.2f}    '+''.join((lambda q:f'{q[2]:5.2f}+-{q[3]:.2f} ({q[0]:5d})  ')(ratio(up&(ill>=a)&(ill<b)&(sep>=c)&(sep<d),sel)) for c,d in((0,15),(15,30),(30,60),(60,90),(90,180))))
    q=ratio(~up,sel); print('Moon down: %.2f+-%.2f (%d)'%(q[2],q[3],q[0]))
print('\nby predicted sky brightening (mag)'); B=[0,1e-6,.1,.3,.6,1,1.5,2,2.5,3,4,9]
print(' '*34+'  '.join(f'{a:.1f}-{b:.1f}'.rjust(9) for a,b in zip(B[1:-1],B[2:])))
for nm,sel in(('all',np.ones(len(lim),bool)),('test-like',el),('limit 13-14',el&(lim<14)),('14-15',el&(lim>=14)&(lim<15)),('15-16',el&(lim>=15)&(lim<16)),('16+',el&(lim>=16))):
    print(f'{nm:12s} Moon down {ratio(dV<=0,sel)[2]:.2f}'.ljust(34)+'  '.join((lambda q:f'{q[2]:.2f}({q[0]})'.rjust(9))(ratio((dV>max(a,1e-6))&(dV<=b),sel)) for a,b in zip(B[1:-1],B[2:])))
