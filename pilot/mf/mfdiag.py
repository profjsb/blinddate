"""Date shift implied by the residuals, split by direction (radial/tangential from plate centre), magnitude, proper motion, tile radius."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,numpy as np,sys
S=bdpaths.DATA; Y=json.load(open(S+'/mf/years.json')); O={o[0]:o for o in json.load(open(S+'/fresh/offaxis.json'))}
def des(D):
    u=D[:,1:3]/600; M=(D[:,5]-13)/2; C=D[:,6]-.9; return np.column_stack([np.ones(len(D)),u,M,M**2,C,u[:,0]**2,u[:,1]**2,u[:,0]*u[:,1]])
def parts(D):
    """per tile: detrended pm, residual, weight"""
    P=np.zeros((len(D),2)); R=P.copy()
    for i in np.unique(D[:,0]):
        q=D[:,0]==i; X=des(D[q]); w=(D[q,9]/D[q,10])[:,None]; Q,_=np.linalg.qr(X*w); a=D[q,3:5]*w; b=D[q,7:9]*w; P[q]=a-Q@(Q.T@a); R[q]=b-Q@(Q.T@b)
    return P,R
dt=lambda P,R,q=slice(None):(P[q]*R[q]).sum()/(P[q]**2).sum(); er=lambda P,q=slice(None):1/np.sqrt((P[q]**2).sum())
if __name__=='__main__':
    print('            all        radial        tangential    |  RA    Dec   | low-pm half  high-pm half | bright 1/3  mid  faint | inner/outer tiles')
    for p in sorted(Y,key=lambda p:(p[:2]!='mf',O[p][4])):
        D=np.load(f'{S}/mf/res_{p}.npy'); P,R=parts(D); X0=np.c_[D[:,11]+D[:,1]/3600,D[:,12]+D[:,2]/3600]; r=np.hypot(*X0.T); n=X0/r[:,None]; t=np.c_[-n[:,1],n[:,0]]
        Pr,Rr=(P*n).sum(1),(R*n).sum(1); Pt,Rt=(P*t).sum(1),(R*t).sum(1); h=np.hypot(*P.T); hm=np.sort(h)[np.searchsorted(np.cumsum(np.sort(h)**2),.5*(h**2).sum())]; g=np.quantile(D[:,5],[1/3,2/3]); a=np.median(r)
        print('%-8s %+5.2f(%.2f) %+5.2f(%.2f) %+5.2f(%.2f) | %+5.2f %+5.2f | %+5.2f %+5.2f(n=%d) | %+5.2f %+5.2f %+5.2f | %+5.2f %+5.2f  r=%.1f  err %+.2f'%(p,dt(P,R),er(P),dt(Pr,Rr),er(Pr),dt(Pt,Rt),er(Pt),dt(P[:,0],R[:,0]),dt(P[:,1],R[:,1]),dt(P,R,h<hm),dt(P,R,h>=hm),(h>=hm).sum(),dt(P,R,D[:,5]<g[0]),dt(P,R,(D[:,5]>=g[0])&(D[:,5]<g[1])),dt(P,R,D[:,5]>=g[1]),dt(P,R,r<a),dt(P,R,r>=a),a,O[p][6]))
