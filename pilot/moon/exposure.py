"""Would the exposure time sharpen the Moon score? Refit with exposure time in place of limiting magnitude, and with both (separately for three depth classes). usage: exposure.py"""
import fitmoon as F,numpy as np
le=np.log10(np.clip(F.z['ex'][F.s],1,300)); lim=F.lim; fld=F.fld; g=F.g; dV=F.dV
def run(K,x,cls):
    F.BL=F.tent(x,K); F.nl=len(K); cv=np.zeros(len(x))
    for c in set(cls):
        for k in range(5): t=(fld%5==k)&(cls==c); m=(fld%5!=k)&(cls==c); cv[t]=F.gain(F.fit(m),t)
    return cv
one=np.zeros(len(le),int); a=run(np.array([13.,14,15,16,17]),lim,one); b=run(np.log10([3.,10,30,60,120]),le,one); c=run(np.log10([3.,10,30,60,120]),le,np.digitize(lim,[14.5,15.5]))
for n,v in(('limiting magnitude',a),('exposure time',b),('both',c)): print(f'{n:20s} information per plate {v.mean():.3f} | '+' '.join('limit %s: %.2f'%(q,v[(lim>=lo)&(lim<hi)].mean()) for q,lo,hi in(('13-14',13,14),('14-15',14,15),('15-16',15,16),('16+',16,99))))
