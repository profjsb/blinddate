"""Each matched asteroid read as its own clock: the time at which its predicted track passes the detection. Also the asteroids predicted and matched at the logged time.
Uses the matching code of rndmatch.py unchanged, up to the point where it would start searching; writes only to this session's folder.
usage: readclock.py ROOT plate Vlim"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import sys,json,os; S=bdpaths.DATA; ME=bdpaths.WORK+'/clock'
sys.dont_write_bytecode=True; RT_,PL_,VC_=sys.argv[1:4]; sys.argv=['x',S if RT_=='.' else f'{S}/{RT_}',PL_,VC_]
exec(open(bdpaths.code('rndmatch.py')).read().split("cand=[]; mean=[]")[0])
tru=Time(P[2].rstrip('Z')).jd; NM={str(n):i for i,n in enumerate(N)}
if RT_=='.': best,site=tru,0; m=json.load(open(f'{S}/show/match_{PL_}.json')); best=m['best']
else: b=json.load(open(f'{S}/{RT_}/show/lt_{PL_}.json'))['both']; best,site=b['best'],b['site']
W=[Site(*q) for q in SITES]
def at(w,i,t):
    k=min(int((t-tg[0])/.125),len(tg)-2); f=(t-tg[k])/.125; a,b=w.st[k],w.st[k+1]; j=[q for q in range(a,b) if w.i[q]==i]
    return (w.x[j[0]]*(1-f)+w.X[j[0]]*f,w.y[j[0]]*(1-f)+w.Y[j[0]]*f,w.v[j[0]]) if j else None
def inv(x,y):
    x,y=np.radians(x/3600),np.radians(y/3600); r=np.hypot(x,y); c=np.arctan(r); d0=np.radians(de0); return float(ra0+np.degrees(np.arctan2(x*np.sin(c),r*np.cos(d0)*np.cos(c)-y*np.sin(d0)*np.sin(c)))),float(np.degrees(np.arcsin(np.cos(c)*np.sin(d0)+y*np.sin(c)*np.cos(d0)/r)))
o=dict(root=RT_,plate=PL_,logged=tru,best=best,site=site,exp=float(P[3]) if len(P)>3 and P[3] not in('',None) else None,vlim=Vl,ast=[])
# what the plate should show at its logged time, from the site that fits best
q=[(w.score(tru),n) for n,w in enumerate(W)]; n=max(q)[1]; o['at_log']=[list(x) for x in W[n].score(tru,True)[1]]; o['at_best']=[list(x) for x in W[site].score(best,True)[1]]
w=W[site]
for nm,v,off,sc in o['at_best']:
    if off>=TOL: continue
    i=NM[nm]; p0=at(w,i,best); d,j=tr.query([p0[0],p0[1]]); h=np.arange(-8,8.001,1/60.); T_=[at(w,i,best+x/24) for x in h]; ok=np.array([x is not None for x in T_]); xy=np.array([x[:2] if x else (np.nan,np.nan) for x in T_]); D_=np.hypot(xy[:,0]-X[j],xy[:,1]-Y[j]); k=int(np.nanargmin(D_)); q_=np.where(ok)[0]; k0,k1=q_[q_>=k-30][0],q_[q_<=k+30][-1]; sp=np.hypot(*(xy[k1]-xy[k0]))/((k1-k0)/60.)
    t=best+h[k]/24; tick=[]
    for x in np.arange(-6,6.01,.5):
        z=at(w,i,tru+x/24); tick.append([float(x)]+(list(inv(z[0],z[1])) if z else [None,None]))
    o['ast'].append(dict(name=nm,V=v,off=off,minutes=float((t-tru)*1440),sd=float(4./sp*60),speed=float(sp),cross=float(D_[k]),edge=bool(k in(0,len(h)-1)),det=list(inv(X[j],Y[j])),tick=tick))
json.dump(o,open(f'{ME}/{PL_}.json','w')); print(PL_,'best-log %+.1f min'%((best-tru)*1440),'at log %d predicted %d matched'%(len(o['at_log']),sum(x[2]<TOL for x in o['at_log'])),'|',' '.join('%s %+.0f±%.0f(%.1f")'%(a['name'].split()[-1][:9],a['minutes'],a['sd'],a['cross']) for a in o['ast']))
