"""PROTOCOL-review3.md, check 2: a starting map that cannot carry the logged date. The stars of a plate are matched to Gaia from nothing: raw scan pixels and instrumental
brightnesses on one side, Gaia's own positions (the catalog's epoch, 2017.5, no motion applied) on the other, with only the scale of the plate series (to 5%) and the field center given.
Rotation, mirror image and offset come from the match. Then wcsfit.py runs unchanged from that map.
usage: r3start.py epochs [workers]      every plate dated with the final fit -> DATA/rv3/epochs.json
       r3start.py roots                 folders DATA/rv3/roots/<test> for a run of the rest of the method, with the new windows"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,math,numpy as np; import wcsfit as W; from scipy.spatial import cKDTree
S=bdpaths.DATA; O=S+'/rv3'; EPOCH=W.REF; PIX=.011      # mm per scan pixel
def seed(px,mag,sky,smag,scale,n=70):
    """(similarity as (parity, a, b), votes): sky = a*z+b with z = x+iy or its mirror image; sky in arcsec. None if no clear winner"""
    d=np.argsort(mag)[:n]; s=np.argsort(smag)[:n]; q=sky[s,0]+1j*sky[s,1]; s0=scale*PIX; i,j=np.triu_indices(len(d),1); a,b=np.where(~np.eye(len(s),dtype=bool)); Q=q[b]-q[a]; best=[]; L=np.ptp(px,0).max()
    for par in(1,-1):
        z=(px[d,0]-px[:,0].mean())+1j*par*(px[d,1]-px[:,1].mean()); Z=z[j]-z[i]; k=abs(Z)>.15*L; Zk,ik=Z[k],i[k]; oQ=np.argsort(abs(Q)); lQ=abs(Q)[oQ]; lo=np.searchsorted(lQ,abs(Zk)*s0*.95); hi=np.searchsorted(lQ,abs(Zk)*s0*1.05)
        e=np.repeat(np.arange(len(Zk)),hi-lo); g=oQ[np.arange(len(e))-np.repeat(np.cumsum(hi-lo)-(hi-lo),hi-lo)+np.repeat(lo,hi-lo)]; al=Q[g]/Zk[e]; H,xe,ye=np.histogram2d(np.log(abs(al)/s0),np.angle(al),bins=[np.linspace(-.052,.052,53),np.linspace(-np.pi,np.pi,1801)])
        H=H+np.roll(H,1,1)
        for f in np.argsort(-H,axis=None)[:6]:
            u,v=np.unravel_index(f,H.shape); al0=s0*np.exp((xe[u]+xe[u+1])/2+1j*ye[v]); r=q[a[g]]-al0*z[ik[e]]; w=abs(np.log(al/al0))<.006; r=r[w]
            if not len(r): continue
            t=cKDTree(np.c_[r.real,r.imag]); c=np.array([len(x) for x in t.query_ball_point(np.c_[r.real,r.imag],25)]); m=int(np.argmax(c)); be=np.median(r[t.query_ball_point([r[m].real,r[m].imag],25)].real)+1j*np.median(r[t.query_ball_point([r[m].real,r[m].imag],25)].imag)
            best.append((mutual(al0*((px[:,0]-px[:,0].mean())+1j*par*(px[:,1]-px[:,1].mean()))+be,sky,15)[0].size,par,al0,be))
    best.sort(key=lambda b:-b[0]); return best
def mutual(p,sky,rad):
    p=np.c_[p.real,p.imag] if np.iscomplexobj(p) else p; a=cKDTree(p); b=cKDTree(sky); r,j=a.query(sky); _,k=b.query(p); g=np.where((r<rad)&(k[j]==np.arange(len(j))))[0]; return g,j[g]
def start(s,mag,scale):
    """cubic map from pixels to Gaia's own positions; returns (map at the detections, matched stars, runner-up)"""
    sky=s.at(EPOCH); B=seed(s.px,mag,sky,s.G[:,4],scale)
    if not B: return None,0,0
    n0,par,al,be=B[0]; z=(s.px[:,0]-s.px[:,0].mean())+1j*par*(s.px[:,1]-s.px[:,1].mean()); p=al*z+be; p=np.c_[p.real,p.imag]; second=max([b[0] for b in B if b[1]!=par or abs(b[2]/al-1)>.02 or abs(b[3]-be)>200] or [0])
    for N,rad in((1,20),(1,12),(2,12),(3,12),(3,8),(3,8),(3,8)):
        g,d=mutual(p,sky,rad)
        if len(g)<40: return None,len(g),second
        X=W.poly(s.u,N); w=np.ones(len(g))
        for _ in range(8): C=W.lsq(X[d],sky[g],w); e=np.hypot(*(sky[g]-X[d]@C).T); w=1/np.sqrt(1+(e/(2*np.median(e)+1e-6))**2)
        p=X@C
    return p,len(g),second
def mags(root,p,s):
    """instrumental brightness of each detection of the fit, by its pixel position"""
    M={}
    for i in range(400):
        f=f'{root}/bar/tiles/{p}_{i}.json'
        if not os.path.exists(f): continue
        r=json.load(open(f))
        if isinstance(r,list):
            for x in csv.DictReader(r):
                if x['x_image'] and x['mag_iso']: M[float(x['x_image']),float(x['y_image'])]=float(x['mag_iso'])
    return np.array([M.get((a,b),99.) for a,b in s.px])
def go(a):
    g,p,r,date,sc=a; from astropy.time import Time; o=dict(group=g)
    try:
        s=W.Fit(r,p); dasch=s.start.copy(); y=Time(date).decimalyear; o['logged']=y
        def fit():
            s.t0=s.scan(); N=s.order() if s.t0 is not None else None; z=s.run(N) if N else None; return z and dict(t=float(z['t']),sig=1.7*float(max(z['formal'],z['jack'])),n=int(z['n']),order=int(z['order']))
        o['old']=fit(); p0,n,second=start(s,mags(r,p,s),sc); o.update(matched=int(n),second=int(second),stars=len(s.G),dets=len(s.px))
        if p0 is not None: d=p0-dasch; o['apart']=[float(np.median(np.hypot(*d.T))),float(np.quantile(np.hypot(*d.T),.95))]; s.start=p0; o['new']=fit()
        else: o['new']=None
    except np.linalg.LinAlgError: o.setdefault('old',None); o['new']=None
    return p,o
if __name__=='__main__':
    sc=json.load(open(S+'/fresh/scales.json')); ser=lambda p:p.rstrip('0123456789')
    if sys.argv[1]=='epochs':
        from concurrent.futures import ProcessPoolExecutor
        yr={r['series']+r['platenum'].zfill(5):r['expdate'].rstrip('Z') for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate']}; J=[('barron',r['plate'],S,yr[r['plate']]) for r in csv.DictReader(open(S+'/bar/barron_comparison.csv'))]
        for g,d in(('held-out 48','mf'),('held-out 32','w2'),('rnd','rnd'),('tb','tb'),('nw','nw'),('na','na'),('mo','mo')): J+=[(g,q['plate'],f"{S}/{d}/fresh/{q['field']}",q['date']) for q in json.load(open(f'{S}/{d}/fresh/sample.json'))]
        J=[j+(sc[ser(j[1])]['asec_mm'],) for j in J]
        if len(sys.argv)>3: J=J[::int(sys.argv[3])]
        with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 10) as ex: R=dict(ex.map(go,J))
        json.dump(R,open(O+'/epochs.json','w')); ok={p:o for p,o in R.items() if o['old'] and o['new']}; d=np.array([o['new']['t']-o['old']['t'] for o in ok.values()]); print('plates',len(R),'dated before',sum(bool(o['old']) for o in R.values()),'now',sum(bool(o['new']) for o in R.values()),'; lost',[p for p,o in R.items() if o['old'] and not o['new']],'gained',[p for p,o in R.items() if o['new'] and not o['old']])
        print('change of epoch: identical to 0.001 yr %d, median %.4f, 95%% %.3f, largest %.2f yr; above 0.1 yr %d; in sigma, largest %.2f'%((abs(d)<.001).sum(),np.median(abs(d)),np.quantile(abs(d),.95),abs(d).max(),(abs(d)>.1).sum(),max(abs(o['new']['t']-o['old']['t'])/o['old']['sig'] for o in ok.values()))); print('above 0.1 yr:',[(p,o['group'],round(o['new']['t']-o['old']['t'],2),round(o['old']['sig'],2)) for p,o in ok.items() if abs(o['new']['t']-o['old']['t'])>.1])
        out=lambda o:abs(o['t']-L)>3*o['sig']; w=[]
        for p,o in ok.items(): L=o['logged']; w.append((p,out(o['old']),out(o['new'])))
        print('logged date outside +-3 sigma before',[x[0] for x in w if x[1]],'now',[x[0] for x in w if x[2]]); e=lambda k,g:np.median([abs(o[k]['t']-o['logged']) for o in ok.values() if o['group'] in g]); print('median error, before and now:',{n:(round(e('old',g),3),round(e('new',g),3)) for n,g in(('Barron',('barron',)),('held-out',('held-out 48','held-out 32')),('Tests 1-5',('rnd','tb','nw','na','mo')))})
        print('match: fraction of the shown stars, min %.2f median %.2f; best over runner-up, min %.1f'%(min(o['matched']/min(o['stars'],o['dets']) for o in ok.values()),np.median([o['matched']/min(o['stars'],o['dets']) for o in ok.values()]),min(o['matched']/max(o['second'],1) for o in ok.values())),'; new map minus the old, median over plates of the median %.2f arcsec, largest %.2f'%(np.median([o['apart'][0] for o in ok.values()]),max(o['apart'][0] for o in ok.values())))
    else:
        R=json.load(open(O+'/epochs.json')); JD=lambda y:2451545+(y-2000)*365.25
        for r in('rnd','tb','nw','na','mo'):
            A=f'{S}/{r}'; B=f'{O}/roots/{r}'; os.makedirs(B+'/show/vec',exist_ok=True)
            for f in os.listdir(A):
                if f not in('show',) and not f.endswith('.log') and not os.path.lexists(f'{B}/{f}'): os.symlink(f'{A}/{f}',f'{B}/{f}')
            for f in os.listdir(A+'/show'):
                if f not in('vec','win.json','pmr.json','pairs.json') and not f.startswith(('ref_','ltp_','lte_','lt_','eb_','tb_','rm_','tbv_')) and not os.path.lexists(f'{B}/show/{f}'): os.symlink(f'{A}/show/{f}',f'{B}/show/{f}')
            for f in os.listdir(A+'/show/vec'):
                if not os.path.lexists(f'{B}/show/vec/{f}'): os.symlink(f'{A}/show/vec/{f}',f'{B}/show/vec/{f}')
            old=json.load(open(A+'/show/win.json')); w={}
            for q in json.load(open(A+'/fresh/sample.json')):
                z=R[q['plate']]['new']
                if not z: continue
                a,b=max(1880.,z['t']-3*z['sig']),min(1995.,z['t']+3*z['sig'])
                if b-a>.05: w[q['plate']]=dict(ra=q['ra'],dec=q['dec'],rad=math.hypot(q['w'],q['h'])/2+1.6,vl=min(q['lim']-1.9,15.5),jd0=JD(a),jd1=JD(b))
            json.dump(w,open(B+'/show/win.json','w')); k=[p for p in w if p in old]; print(r,'windows',len(w),'before',len(old),'; edges moved, median %.1f d, largest %.0f d'%(np.median([max(abs(w[p][e]-old[p][e]) for e in('jd0','jd1')) for p in k]),max(max(abs(w[p][e]-old[p][e]) for e in('jd0','jd1')) for p in k)))
