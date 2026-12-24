"""Do Gaia neighbours predict each star's residual? Photocentre shift = flux-weighted offset of neighbours inside the image (Gaussian weight, FWHM from the plate)."""
import json,numpy as np
from scipy.spatial import cKDTree
from mfvar import mod,root,O as OO
from mfdiag import *
def shift(p,D,fw=None):
    m=mod(root(p,O[p][1])); G=m.G; y=Y[p]; ra0,de0=G[:,0].mean(),G[:,1].mean(); c=np.cos(np.radians(de0)); out=np.zeros((len(D),2)); T=np.array(m.T); near=np.zeros(len(D))
    XY=np.c_[(G[:,0]-ra0)*c,G[:,1]-de0]*3600; tr=cKDTree(XY); s=O[p][2]*.011    # scan pixel 11 micron
    for i in np.unique(D[:,0]).astype(int):
        q=np.where(D[:,0]==i)[0]; ra,de=T[i]; sra=ra+D[q,1]/3600/np.cos(np.radians(de)); sde=de+D[q,2]/3600; X=np.c_[(sra-ra0)*c,sde-de0]*3600
        d,k=tr.query(X); F=np.median(D[:,17])*s/2.355
        for a,(kk,nb) in enumerate(zip(k,tr.query_ball_point(XY[k],15.))):
            nb=[n for n in nb if n!=kk]
            if not nb: continue
            dx=XY[nb]-XY[kk]; r=np.hypot(*dx.T); w=10**(-.4*(G[nb,4]-G[kk,4]))*np.exp(-r**2/(4*F**2)); out[q[a]]=(w[:,None]*dx).sum(0)/(1+w.sum()); near[q[a]]=w.sum()
    return out,near,F
if __name__=='__main__':
    for p in ['mf11700','mf10584','mf38511','mf39892','mf39097','mf27054','mf33500','mf29961','b62079','b74481','ir09069']:
        D=np.load(f'{S}/mf/res_{p}.npy'); B,n,F=shift(p,D); ok=(D[:,9]>.5); b=ok&(np.hypot(*B.T)>.3); P,R=parts(D)
        clean=np.hypot(*B.T)<.05
        E=D.copy(); sl=(B[b]*D[b,7:9]).sum()/(B[b]**2).sum(); E[:,7:9]-=sl*B; P2,R2=parts(E)
        print(p,'sigma %.1f"'%F,'stars with shift>.3": %.2f'%(b.sum()/ok.sum()),'corr %.2f slope %.2f'%(np.corrcoef(B[b].ravel(),D[b,7:9].ravel())[0,1],sl),'| dt all %+.2f corrected %+.2f  unblended only %+.2f (%.2f) n %d  blended only %+.2f'%(dt(P,R),dt(P2,R2),*(lambda PP,RR:(dt(PP,RR),er(PP)))(*parts(D[clean])),clean.sum(),dt(P,R,~clean)))
