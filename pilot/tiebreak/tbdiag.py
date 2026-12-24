import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,glob,numpy as np
S=bdpaths.DATA; R=S+'/rnd'; from astropy.time import Time
P=json.load(open(R+'/show/plates.json')); D={}; bad=[]
for f in sorted(glob.glob(R+'/show/tbv_*.npz')):
    p=f.split('tbv_')[1][:-4]; z=np.load(f); L=z['LV']; I=json.loads(str(z['info'])); t=Time(P[p][2].rstrip('Z')).jd; j=int(round((t-float(z['tf0']))*144))
    if not(0<=j<L.shape[1]) or not len(L): continue
    for l,(n,ty,_) in zip(L,I): D.setdefault(ty,[]).append((float(l[j]),float(l.mean()),p,n)); 
for ty,q in D.items():
    a=np.array([x[0] for x in q]); m=np.array([x[1] for x in q]); print(ty,'n',len(q),'mean lnL at log %.2f, at random time %.2f; gain per star %.2f; share worse than -3: %.0f%% (random %s)'%(a.mean(),m.mean(),(a-m).mean(),100*np.mean(a<-3),''))
    print('   worst',[(round(x[0],1),x[2],x[3]) for x in sorted(q)[:9]])
