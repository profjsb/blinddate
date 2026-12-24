"""Asteroids identified on one plate: detected position, and the predicted motion over the exposure (tangent plane at the plate centre). usage: trpos.py ROOT plate Vlim"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json; S=bdpaths.DATA; RT_,PL_,VC_=sys.argv[1:4]; sys.argv=['x',f'{S}/{RT_}',PL_,VC_]
exec(open(bdpaths.code('rndmatch.py')).read().split("cand=[]; mean=[]")[0])
B_=json.load(open(f'{S}/{RT_}/show/tb_{PL_}.json'))['both']; t0_=B_['best']; W=Site(*SITES[B_['site']]); NM_={str(n):i for i,n in enumerate(N)}; O_=[]
def at(i,t):
    k=min(int((t-tg[0])/.125),len(tg)-2); f=(t-tg[k])/.125; a,b=W.st[k],W.st[k+1]; j=[q for q in range(a,b) if W.i[q]==i]; return (W.x[j[0]]*(1-f)+W.X[j[0]]*f,W.y[j[0]]*(1-f)+W.Y[j[0]]*f,W.v[j[0]]) if j else None
def inv(x,y):
    x,y=np.radians(x/3600),np.radians(y/3600); r=np.hypot(x,y); c=np.arctan(r); d0=np.radians(de0); return ra0+np.degrees(np.arctan2(x*np.sin(c),r*np.cos(d0)*np.cos(c)-y*np.sin(d0)*np.sin(c))),np.degrees(np.arcsin(np.cos(c)*np.sin(d0)+y*np.sin(c)*np.cos(d0)/r))
for m in B_['matches']:
    if m[2]>=12: continue
    i=NM_[m[0]]; p0=at(i,t0_); k=min(int((t0_-tg[0])/.125),len(tg)-2); a,b=at(i,tg[k]+1e-6),at(i,tg[k]+.125-1e-6)
    if not(a and b): continue
    d,j=tr.query([p0[0],p0[1]]); vx,vy=[(b[q]-a[q])/3. for q in(0,1)]; r1=inv(X[j],Y[j]); r2=inv(X[j]+vx,Y[j]+vy); cd=np.cos(np.radians(r1[1]))
    O_.append(dict(root=RT_,plate=PL_,name=m[0],V=m[1],off=float(d),ra=float(r1[0]%360),dec=float(r1[1]),vra=float((r2[0]-r1[0])*3600*cd),vdec=float((r2[1]-r1[1])*3600)))
json.dump(O_,open(f'{S}/trail/pos/{PL_}.json','w')); print(PL_,[(o['name'],round(float(np.hypot(o['vra'],o['vdec'])),1)) for o in O_])
