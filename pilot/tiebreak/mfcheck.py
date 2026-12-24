import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys; S=bdpaths.DATA; p=sys.argv[1]; V=sys.argv[2]; sys.argv=['x',S+'/rnd',p,V]; 
exec(open(bdpaths.code('rndmatch.py')).read().split("cand=[]; mean=[]")[0]); tru=Time(P[2].rstrip('Z')).jd; W=[Site(*q) for q in SITES]; print(p,P)
z=np.load(f'{S}/rnd/show/ptv_{p}.npz'); L=z['LV'].sum(0); I=json.loads(str(z['info'])); t0=float(z['tf0'])
for h in(-6.53,0,6.53,6.72):
    t=tru+h/24; r,d=sun(np.array([t])); v=np.interp(t,t0+np.arange(len(L))/144,L); print('log %+.2f h | variables %.1f |'%(h,v),' | '.join('%s: Sun %.0f field %.0f asteroids %.1f %s'%(n,alt(t,r,d,*SITES[k])[0],alt(t,np.radians(ra0),np.radians(de0),*SITES[k]),W[k].score(t),[(m[0],m[1],m[2]) for m in W[k].score(t,True)[1]]) for k,n in((1,'Arequipa'),(2,'Bloemfontein'))))
g=np.arange(-12,12,1/6.); v=np.interp(tru+g/24,t0+np.arange(len(L))/144,L); j=int(np.argmax(v)); print('best variable time within 12 h: %+.2f h, score %.1f; 3-sigma-like range (within 2): %s'%(g[j],v[j],(round(g[v>v[j]-2].min(),2),round(g[v>v[j]-2].max(),2))))
