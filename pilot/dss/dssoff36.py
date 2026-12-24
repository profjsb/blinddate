"""Design study: by how much do DSS header times miss the asteroid trails? For each predicted asteroid, step the assumed mid-exposure time over +-14 h around the header time and
look for an unmatched detection with the right place, length and angle. Prints every hit; the true offset repeats from asteroid to asteroid, chance hits do not.
usage: dssoff.py DIR FIT.json AST_log.npz OUT.json"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np
OUT=bdpaths.root(sys.argv[4]); ARG=[bdpaths.root(x) for x in sys.argv[1:4]]; sys.argv=['x']+ARG
import importlib.util; S=bdpaths.DATA; 
import dsstrail as T
F=T.F; D=ARG[0]; from astropy.time import Time; from scipy.spatial import cKDTree; from concurrent.futures import ProcessPoolExecutor
def job(n):
    k=T.ids[n]; r=T.R.get(k); out=[]
    if r is None: return out
    m=re.match(r'(\d{4}-\d\d-\d\d)T(\d+):(\d+)',r['DATE-OBS'] or '')
    if not m: return out
    j0=Time(m[1]).jd+int(m[2])/24+int(m[3])/1440.; site='S' if r['SURVEY'].startswith('SERC') else 'P'; h=T.H[T.H[:,0]==n]; z=np.load(f'{D}/det/{k}.npz'); s=F.Fit(D,k); q=s.run(s.order(7)); c0=(s.r0,s.d0); x=np.c_[z['x'],z['y']]; nb=len(F.powers(q['order']))
    fn=lambda u:F.poly((u-s.x0)/s.h,q['order'])@q['B'][:nb]; pos=fn(x); free=cKDTree(s.at(q['t'])).query(pos)[0]>3.5; half=np.abs(pos).max(0); a=z['a'][free]*1.7*np.sqrt(12); b=z['b'][free]*1.7*np.sqrt(12); th=z['th'][free]; xf=x[free]; v=np.c_[np.cos(th),np.sin(th)]; dv=fn(xf+3*v)-fn(xf-3*v); dv/=np.hypot(*dv.T)[:,None]; pf=pos[free]
    g=np.arange(-36,36.01,.05)
    for i in np.unique(h[:,1]):
        gg=h[h[:,1]==i]; w=gg[np.argmin(abs(gg[:,2]-j0))]
        if abs(w[2]-j0)>1.6 or w[3]>18.7: continue
        ra,de=T.ephem(w,j0+g/24,site); p=F.tan(ra,de,*c0); mu=np.gradient(p,g,axis=0); rate=np.hypot(*mu.T); L=rate*r['EXPOSURE']/60; e=mu/rate[:,None]; inside=(abs(p)<half-5).all(1)
        if L[len(g)//2]<10 or not inside.any(): continue
        dd,c=cKDTree(p).query(pf); near=np.where(dd<6)[0]; best=[]
        for u in near:
            c1=c[u]
            if not inside[c1]: continue
            d=pf[u]-p[c1]; al=d@e[c1]; ac=d@np.array([-e[c1][1],e[c1][0]]); ang=np.degrees(np.arccos(min(1,abs(dv[u]@e[c1]))))
            if abs(ac)<3 and ang<12 and abs(a[u]-L[c1])<max(5,.3*L[c1]) and a[u]>1.25*b[u]: best.append((round(float(g[c1]+al/rate[c1]),3),round(float(ac),1),round(float(a[u]),0),round(float(L[c1]),0),round(float(ang),0)))
        out.append(dict(id=k,survey=r['SURVEY'],plate=r['PLATEID'],date=r['DATE-OBS'],exp=r['EXPOSURE'],ast=str(T.names[int(i)]),V=round(float(w[3]),1),L=round(float(L[len(g)//2]),0),range=[round(float(g[inside][0]),1),round(float(g[inside][-1]),1)],hits=best))
    return out
if __name__=='__main__':
    import multiprocessing as mp
    with ProcessPoolExecutor(8,mp_context=mp.get_context('fork')) as ex: O=[x for y in ex.map(job,range(len(T.ids))) for x in y]
    json.dump(O,open(OUT,'w'))
    for v in sorted({o['survey'] for o in O}):
        q=[o for o in O if o['survey']==v]; h=[x[0] for o in q for x in o['hits']]; print(v,'asteroids',len(q),'with a hit',sum(bool(o['hits']) for o in q),'hits',len(h)); print('  offsets of mid-exposure from the header time, h:',np.histogram(h,np.arange(-36,36.5,1))[0].tolist())
        for o in q:
            if o['hits'] or o['V']<17.3: print('   ',o['date'],o['exp'],o['ast'][:16],'V',o['V'],'L',o['L'],'covered',o['range'],o['hits'][:5])
