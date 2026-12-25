"""PROTOCOL-review5.md, check 3: positions of our own for the filter and asteroid steps. A plate's central block is dated from the date-free start (r3start.py); that map is carried
outward patch by patch over the searched area, with reference stars moved to the epoch of that fit, and gives every detection a position without DASCH's.
usage: r5own.py [workers] [every]   writes DATA/rv5/pos/<plate>.npz, the folders DATA/rv5/roots/, and pilot/results/review5/own.json"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import csv,glob,json,math,numpy as np, wcsfit as W, r3start as S3, r5band as B5; from scipy.spatial import cKDTree; from scipy.stats import poisson; from concurrent.futures import ProcessPoolExecutor
D=bdpaths.DATA; O=D+'/rv5'; TESTS=('rnd','tb','nw','na','mo')
def untan(x,r0,d0):
    a,b=np.radians(x[:,0]/3600),np.radians(x[:,1]/3600); d=np.radians(d0); r=np.hypot(a,b); c=np.arctan(r); r=np.maximum(r,1e-12); return (r0+np.degrees(np.arctan2(a*np.sin(c),r*np.cos(d)*np.cos(c)-b*np.sin(d)*np.sin(c))))%360,np.degrees(np.arcsin(np.cos(c)*np.sin(d)+b*np.sin(c)*np.cos(d)/r))
def robust(X,Y,it=8):
    w=np.ones(len(X))
    for _ in range(it): C=W.lsq(X,Y,w); e=np.hypot(*(Y-X@C).T); w=1/np.sqrt(1+(e/(2*np.median(e)+1e-6))**2)
    return C,e
def go(a):
    r,q,sc=a; p=q['plate']; root=f"{D}/{r}/fresh/{q['field']}"; o=dict(test=r,plate=p)
    try: s=W.Fit(root,p); p0,_,_=S3.start(s,S3.mags(root,p,s),sc)
    except (np.linalg.LinAlgError,ValueError): return o
    if p0 is None: return o
    s.start=p0; s.t0=s.scan(); N=s.order() if s.t0 is not None else None; z=s.run(N) if N else None
    if z is None: return o
    nb=len(W.powers(z['order'])); ra,de=untan(W.poly(s.u,z['order'])@z['B'][:nb],s.r0,s.d0); o['t']=float(z['t'])
    # filter step on these positions
    b=json.load(open(f'{D}/{r}/show/band.json')).get(p,{}); new={(round(x,3),round(y,3)):(i,j) for (x,y),i,j in zip(s.px,ra,de)}; m=B5.mod(root); T=m.json.load
    class J:      # json for passband.stars: the same tile files with the positions replaced
        @staticmethod
        def load(f):
            R=T(f)
            if not isinstance(R,list) or len(R)<2 or 'x_image' not in R[0]: return R
            L=list(csv.DictReader(R)); out=['ra_deg,dec_deg,mag_iso']
            for x in L:
                k=(round(float(x['x_image']),3),round(float(x['y_image']),3)) if x['x_image'] and x['y_image'] else None
                if k in new: out.append('%.7f,%.7f,%s'%(*new[k],x['mag_iso']))
            return out
    old=m.json; m.json=J
    try: v=m.job(p)
    except ValueError: v=dict(plate=p,n=0)
    finally: m.json=old
    o['band']={k:x for k,x in v.items() if k!='curve'}; o['band0']={k:b.get(k) for k in('n','syn','syn_err')}
    # detections of the asteroid step
    Q={}
    for f in glob.glob(f'{D}/{r}/show/{p}/*_*.json'):
        d=json.load(open(f))
        if isinstance(d,list):
            for x in d:
                if x[2]: Q[round(float(x[0]),1),round(float(x[1]),1)]=(float(x[2]),float(x[3]))
    px=np.array(list(Q)); dd=np.array(list(Q.values())); r0,d0=q['ra'],q['dec']; c0=(px.min(0)+px.max(0))/2; h=(px.max(0)-px.min(0)).max()/2; u=(px-c0)/h; ub=(s.px-c0)/h; yb=W.tan(ra,de,r0,d0); C,_=robust(W.poly(ub,1),yb); R=[]
    for i in range(16):
        f=f'{O}/stars/{p}_{i}.csv'
        if os.path.exists(f):
            t=np.array([[float(v) for v in l.split(',')] for l in open(f).read().split('\n')[1:] if l]).reshape(-1,6)
            t=t[t[:,5]<q['lim']]      # stars the plate can show
            if len(t)>5: y=o['t']-t[:,2]; R.append(W.tan(t[:,0]+t[:,3]/3.6e6*y/np.cos(np.radians(t[:,1])),t[:,1]+t[:,4]/3.6e6*y,r0,d0))
    mid=yb.mean(0); R.sort(key=lambda t:np.hypot(*(np.median(t,0)-mid))); GX,GY=[ub[::max(1,len(ub)//400)]],[yb[::max(1,len(ub)//400)]]; used=0; n=1
    done=set()
    for go_ in range(3):      # patches that failed are tried again with the better map
        for k,t in enumerate(R):
            if k in done: continue
            pos=W.poly(u,n)@C; c=np.median(t,0); i=np.where((abs(pos-c)<1000).all(1))[0]
            if len(i)<8: continue
            off=None
            for rad in(40,150):      # common offset of detections and stars: narrow search first, then wide; taken only if chance would give it less than once in 100 patches
                pr=cKDTree(pos[i]).query_ball_point(t,rad); e=np.repeat(np.arange(len(t)),[len(x) for x in pr]); j=np.array([y for x in pr for y in x],int)
                if len(j)<4: continue
                of=t[e]-pos[i][j]; tr=cKDTree(of); cn=np.array([len(x) for x in tr.query_ball_point(of,6)]); b=int(np.argmax(cn))
                if poisson.sf(cn[b]-2,len(j)*36/rad**2)*len(j)<.01: off=np.median(of[tr.query_ball_point(of[b],6)],0); break
            if off is None: continue
            g,d=S3.mutual(pos[i]+off,t,8); GX.append(u[i[d]]); GY.append(t[g]); used+=1; done.add(k); n=1 if used<4 else 2 if used<10 else 3; C,_=robust(W.poly(np.concatenate(GX),n),np.concatenate(GY))
    o['patches']=used; o['of']=len(R)
    if used<6: return o
    A=np.concatenate(R)
    top=4 if used>=14 else 3 if used>=10 else 2
    for n,rad in((min(top,3),12),(top,8),(top,6),(top,6)):
        pos=W.poly(u,n)@C if W.poly(u,n).shape[1]==len(C) else pos; g,d=S3.mutual(pos,A,rad); C,e=robust(W.poly(np.r_[u[d],GX[0]],n),np.r_[A[g],GY[0]]); pos=W.poly(u,n)@C
    e=np.hypot(*(A[g]-pos[d]).T); x=W.tan(dd[:,0],dd[:,1],r0,d0)-pos; o.update(stars=len(g),rms=float(np.median(e)/1.177),apart=float(np.median(np.hypot(*x.T))),apart95=float(np.quantile(np.hypot(*x.T),.95)),apart99=float(np.quantile(np.hypot(*x.T),.99))); ra,de=untan(pos,r0,d0); os.makedirs(O+'/pos',exist_ok=True); np.savez(f'{O}/pos/{p}.npz',px=px,ra=ra,de=de); return o
if __name__=='__main__':
    sc=json.load(open(D+'/fresh/scales.json')); J=[(r,q,sc[q['plate'].rstrip('0123456789')]['asec_mm']) for r in TESTS for q in json.load(open(f'{D}/{r}/fresh/sample.json'))]; J=J[::int(sys.argv[2])] if len(sys.argv)>2 else J
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 11) as ex: R=list(ex.map(go,J))
    ok=[o for o in R if 'rms' in o]; print('plates',len(R),'dated',sum('t' in o for o in R),'; own map over the whole area',len(ok),'; failed',[(o['plate'],o.get('patches'),o.get('of')) for o in R if 'rms' not in o]); f=lambda k:np.array([o[k] for o in ok]); print('patches used, median %.0f of 16, fewest %d; stars, median %.0f; scatter per axis, median %.2f, largest %.2f arcsec'%(np.median(f('patches')),f('patches').min(),np.median(f('stars')),np.median(f('rms')),f('rms').max())); print('own position minus DASCH: median of a plate, over plates median %.2f, largest %.2f; 95%% of a plate, median %.2f, largest %.2f arcsec'%(np.median(f('apart')),f('apart').max(),np.median(f('apart95')),f('apart95').max()),[(o['plate'],round(o['apart'],1),round(o['apart95'],1)) for o in sorted(ok,key=lambda o:-o['apart95'])[:6]])
    an=lambda b:b.get('n',0)>=40 and b.get('syn') is not None and b['syn_err']<30; near=lambda b:min(B5.BAND,key=lambda c:abs(B5.BAND[c]-b['syn'])); q=[o for o in R if 'band' in o]; both=[o for o in q if an(o['band']) and an(o['band0'])]; print('filter: answers before %d, now %d; lost'%(sum(an(o['band0']) for o in q),sum(an(o['band']) for o in q)),[o['plate'] for o in q if an(o['band0']) and not an(o['band'])],'gained',[(o['plate'],round(o['band']['syn'])) for o in q if an(o['band']) and not an(o['band0'])],'; wavelength change, median %.1f, largest %.1f nm; band changes'%(np.median([abs(o['band']['syn']-o['band0']['syn']) for o in both]),max(abs(o['band']['syn']-o['band0']['syn']) for o in both)),[o['plate'] for o in both if near(o['band'])!=near(o['band0'])])
    if len(sys.argv)<=2:
        json.dump(R,open(bdpaths.RESULTS+'/review5/own.json','w'),indent=0); K={o['plate']:o for o in R}
        for r in TESTS:
            A,B=f'{D}/rv3/roots/{r}',f'{O}/roots/{r}'; os.makedirs(B+'/show',exist_ok=True)
            for f in os.listdir(A):
                if f!='show' and not os.path.lexists(f'{B}/{f}'): os.symlink(os.path.realpath(f'{A}/{f}'),f'{B}/{f}')
            for f in os.listdir(A+'/show'):
                if f not in('win.json','band.json') and not os.path.lexists(f'{B}/show/{f}'): os.symlink(os.path.realpath(f'{A}/show/{f}'),f'{B}/show/{f}')
            w=json.load(open(A+'/show/win.json')); json.dump({p:v for p,v in w.items()},open(B+'/show/win.json','w')); json.dump({p:K[p].get('band',dict(plate=p,n=0)) for p in w},open(B+'/show/band.json','w'))
