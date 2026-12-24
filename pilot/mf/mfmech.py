"""Mechanism tests on saved residuals (seconds). Extra regressors built from the plate's own image measurements; and image shape against plate position."""
import json,numpy as np
from mfdiag import *
def spl(v,k=5):
    q=np.unique(np.quantile(v,np.linspace(0,1,k))); return np.column_stack([np.clip(v-a,0,None) for a in q[:-1]])
def ctx(D):
    X0=np.c_[D[:,11]+D[:,1]/3600,D[:,12]+D[:,2]/3600]; r=np.hypot(*X0.T); return X0,r
def solve(D,mk,glob=None,sel=None):
    if sel is not None: D=D[sel]
    P=[];R=[];keep=[]
    for i in np.unique(D[:,0]):
        q=D[:,0]==i
        X=mk(D[q]); 
        if q.sum()<X.shape[1]+8: continue
        w=(D[q,9]/D[q,10])[:,None]; Q,_=np.linalg.qr(X*w); a=D[q,3:5]*w; b=D[q,7:9]*w; P.append(a-Q@(Q.T@a)); R.append(b-Q@(Q.T@b))
    P=np.concatenate(P);R=np.concatenate(R); return dt(P,R),er(P)
ell=lambda D:np.nan_to_num(D[:,15]); la=lambda D:np.log10(np.clip(np.nan_to_num(D[:,18]),1e-7,None))+4.5; fw=lambda D:np.clip(np.nan_to_num(D[:,17]),0,40)/12-1
V={'frozen':des,'+area':lambda D:np.c_[des(D),la(D),la(D)**2],'+area,ell,fwhm':lambda D:np.c_[des(D),la(D),la(D)**2,ell(D),fw(D)],'spline m':lambda D:np.c_[des(D),spl(D[:,5])],'spline c':lambda D:np.c_[des(D),spl(D[:,6])],
 'spl m,c,area':lambda D:np.c_[des(D),spl(D[:,5],4),spl(D[:,6],4),spl(la(D),4)]}
isblend=lambda D:np.isfinite(D[:,23]); 
if __name__=='__main__':
    print('%-9s %5s'%('','r'),*['%13s'%v for v in V],'%13s'%'no blends','%13s'%'ell<median')
    for p in sorted(Y,key=lambda p:(p[:2]!='mf',O[p][4])):
        D=np.load(f'{S}/mf/res_{p}.npy'); print('%-9s %5.1f'%(p,O[p][4]),*['%+6.2f (%.2f)'%solve(D,V[v]) for v in V],'%+6.2f (%.2f)'%solve(D,des,sel=~isblend(D)),'%+6.2f (%.2f)'%solve(D,des,sel=ell(D)<np.median(ell(D))),'blend %.2f'%isblend(D).mean())
    print('\nimage shape: median ellipticity, FWHM; mean cos2(theta-radial) (+1 radial, -1 tangential) for bright and faint thirds; radial shift faint-minus-bright')
    for p in sorted(Y,key=lambda p:(p[:2]!='mf',O[p][4])):
        D=np.load(f'{S}/mf/res_{p}.npy'); X0,r=ctx(D); pa=np.degrees(np.arctan2(X0[:,0],X0[:,1])); g=np.quantile(D[:,5],[1/3,2/3]); c2=np.cos(2*np.radians(D[:,16]-pa)); e=ell(D); b=D[:,5]<g[0]; ft=D[:,5]>=g[1]
        c2b=np.cos(2*np.radians(90-D[:,16]-pa)); print('%-9s r %.1f cm  ell %.2f  fwhm %.1f px  align bright %+.2f faint %+.2f (alt %+.2f %+.2f)'%(p,O[p][4],np.median(e),np.median(D[:,17]),np.average(c2[b],weights=e[b]),np.average(c2[ft],weights=e[ft]),np.average(c2b[b],weights=e[b]),np.average(c2b[ft],weights=e[ft])))
