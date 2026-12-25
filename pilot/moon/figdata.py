"""Numbers for the paper's Moon figure: observed over expected exposures of test-like plates (scale<=450 arcsec/mm, limit>=13). Writes pilot/figures/data/moon.json. usage: figdata.py"""
import moonlib,bdpaths,json,os,numpy as np
z=np.load(bdpaths.DATA+'/moon_habits.npz'); s=(z['sca']<=450)&(z['lim']>=13); g=z['good'][s]; W=g/g.sum(1,keepdims=True); ill,sep,ma,dV=(z[k][s] for k in('ill','sep','malt','dV')); lim=z['lim'][s]; ex=z['ex'][s]; up=ma>0
night=np.unique(np.c_[np.floor(z['jd'][s]-.5+(z['site'][s]=='B')*.3),z['site'][s]=='N'],axis=0,return_inverse=True)[1].ravel(); rg=np.random.default_rng(1); n=night.max()+1
def r(m,sel=None):
    """count, expected, ratio, and its 16-84% range from resampling whole nights"""
    sel=np.ones(len(lim),bool) if sel is None else sel; o=np.bincount(night[sel],m[sel,14],n); e=np.bincount(night[sel],(m*W).sum(1)[sel],n); b=[(lambda i:o[i].sum()/max(e[i].sum(),1e-9))(rg.integers(0,n,n)) for _ in range(200)]; return [int(o.sum()),round(float(e.sum()),1),round(float(o.sum()/e.sum()),4),*[round(float(x),4) for x in np.quantile(b,[.16,.84])]]
S=[(0,15),(15,30),(30,45),(45,60),(60,90),(90,120),(120,180)]; P=[('under half lit',0,.5),('50-90% lit',.5,.9),('over 90% lit',.9,1.01)]; V=[(0,.3),(.3,.8),(.8,1.3),(1.3,1.8),(1.8,2.3),(2.3,2.8),(2.8,3.4),(3.4,9)]; L=[('13-15',13,15),('15-16',15,16),('16 or deeper',16,99)]
D=dict(n=int(s.sum()),sep=[dict(label=a,sep=[(x+y)/2 for x,y in S],r=[r(up&(ill>=b)&(ill<c)&(sep>=x)&(sep<y)) for x,y in S]) for a,b,c in P],depth=[dict(label=a,dV=[(x+y)/2 if y<9 else 3.8 for x,y in V],r=[r((dV>x)&(dV<=y),(lim>=b)&(lim<c)) for x,y in V],down=r(~up,(lim>=b)&(lim<c))) for a,b,c in L],down=r(~up),near_full_30=r(up&(ill>=.9)&(sep<30)),deep_full=r(up&(ill>=.9),lim>=16),deep=int((lim>=16).sum()),exptime={k:float(np.median(ex[m&(ex>0)])) for k,m in(('down',dV[:,14]<=0),('brightest',dV[:,14]>3))})
json.dump(D,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','figures','data','moon.json'),'w')); print({k:D[k] for k in('n','down','near_full_30','deep_full','deep','exptime')})
for q in D['sep']+D['depth']: print(q['label'],[(x[0],x[2]) for x in q['r']])
