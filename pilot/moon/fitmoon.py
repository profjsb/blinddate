"""Fit the Moon score: a conditional choice model. Each logged exposure 'chose' its night among the allowed nights within 14 days at the same sidereal
time, with probability proportional to exp(u); u depends on the predicted sky brightening dV and the plate's limiting magnitude, linear between knots,
zero for a dark sky. Test-like plates only (scale<=450 arcsec/mm, limit>=13); the blind-test plates are left out. Writes pilot/moon/moonscore.json."""
import moonlib as L,bdpaths,json,os,numpy as np
from scipy.optimize import minimize
z=np.load(bdpaths.DATA+'/moon_habits.npz'); s=(z['sca']<=450)&(z['lim']>=13); g=z['good'][s]; dV=z['dV'][s]; lim=z['lim'][s]; VK=np.array([0,.3,.7,1.2,1.8,2.4,3.0,4.0]); LK=np.array([13.,14,15,16,17]); FLOOR=float(np.log(.01))
def tent(x,K):
    x=np.clip(x,K[0],K[-1]); k=np.clip(np.searchsorted(K,x,'right')-1,0,len(K)-2); f=(x-K[k])/(K[k+1]-K[k]); B=np.zeros(x.shape+(len(K),),'f4'); np.put_along_axis(B,k[...,None],(1-f)[...,None],-1); np.put_along_axis(B,(k+1)[...,None],f[...,None],-1); return B
BV=tent(dV,VK)[...,1:]; BL=tent(lim,LK); nv,nl=BV.shape[-1],len(LK); fld=np.unique(np.round(np.c_[z['ra'][s]//20,z['de'][s]//20]),axis=0,return_inverse=True)[1].ravel()
def fit(m,lam=2.):
    bv,bl,gg=BV[m],BL[m],g[m]
    def f(t):
        U=t.reshape(nv,nl); u=np.einsum('ijk,kl,il->ij',bv,U,bl,optimize=True); u=np.where(gg,u,-1e9); mx=u.max(1,keepdims=True); p=np.exp(u-mx); S=p.sum(1,keepdims=True); p/=S; ll=(u[:,14]-mx[:,0]-np.log(S[:,0])).sum(); G=np.einsum('ik,il->kl',bv[:,14]-np.einsum('ij,ijk->ik',p,bv),bl,optimize=True)
        d1=np.diff(U,axis=1); d2=np.diff(np.vstack([np.zeros(nl),U]),2,axis=0); R=np.zeros_like(U); R[:,1:]+=2*d1; R[:,:-1]-=2*d1; E=np.zeros((nv+1,nl)); E[2:]+=2*d2; E[1:-1]-=4*d2; E[:-2]+=2*d2; return -(ll-lam*((d1**2).sum()+(d2**2).sum())),-(G-lam*(R+E[1:])).ravel()
    return minimize(f,np.zeros(nv*nl),jac=True,method='L-BFGS-B').x.reshape(nv,nl)
def gain(U,m):
    u=np.maximum(np.einsum('ijk,kl,il->ij',BV[m],U,BL[m],optimize=True),FLOOR); return u[:,14]-np.log(np.where(g[m],np.exp(u),0).sum(1)/g[m].sum(1))
if __name__=='__main__':
    A=np.ones(len(lim),bool); U=fit(A); cv=np.zeros(len(lim))
    for k in range(5): t=fld%5==k; cv[t]=gain(fit(~t),t)
    json.dump(dict(dV=VK.tolist(),lim=LK.tolist(),u=np.vstack([np.zeros(nl),U]).round(3).tolist(),floor=FLOOR,n=int(len(lim))),open(os.path.dirname(os.path.abspath(__file__))+'/moonscore.json','w')); print(len(lim),'exposures; score by brightening (rows) and limit',LK)
    for v,r in zip(VK[1:],U): print('%.1f'%v,' '.join('%6.2f'%x for x in r))
    print('information per plate on unseen fields (ln units): mean %.3f'%cv.mean()); 
    for a,b in((13,14),(14,15),(15,16),(16,19)): m=(lim>=a)&(lim<b); print(f'  limit {a}-{b}: {m.sum()} plates, mean {cv[m].mean():.3f}, best 10% {np.quantile(cv[m],.9):.2f}, worst 1% {np.quantile(cv[m],.01):.2f}')
    for th in(1,2,3,4):
        u=np.maximum(np.einsum('ijk,kl,il->ij',BV,U,BL,optimize=True),FLOOR); print(f'  random allowed nights scoring below -{th}: %.1f%%; real ones %.2f%%'%(100*((u<-th)&g).sum()/g.sum(),100*(u[:,14]<-th).mean()))
