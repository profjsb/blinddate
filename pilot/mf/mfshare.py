"""Same stars on different plates of one field: how alike are their residuals, and how alike are the date shifts? Needs mf/res_*.npy. Usage: mfshare.py <field> plates..."""
import sys,numpy as np
from mfdiag import *
def run(ps):
    D={p:np.load(f'{S}/mf/res_{p}.npy') for p in ps}; K={p:{(int(a),round(b,3),round(c,3)):k for k,(a,b,c) in enumerate(D[p][:,:3])} for p in ps}; out=[]
    for a in range(len(ps)):
        for b in range(a+1,len(ps)):
            c=[k for k in K[ps[a]] if k in K[ps[b]]]; x=D[ps[a]][[K[ps[a]][k] for k in c]]; y=D[ps[b]][[K[ps[b]][k] for k in c]]; ok=(x[:,9]>.7)&(y[:,9]>.7)
            br=ok&(x[:,5]<np.quantile(x[:,5],.33)); cc=lambda q:np.mean([np.corrcoef(x[q,k],y[q,k])[0,1] for k in(7,8)]); out.append((ps[a],ps[b],len(c),cc(ok),cc(br)))
    return out
if __name__=='__main__':
    for r in run(sys.argv[1:]): print('%s %s common %d corr all %.2f bright %.2f'%r)
