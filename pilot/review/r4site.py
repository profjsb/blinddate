"""PROTOCOL-review4.md, check 1: does the sky place the 1926 run at Arequipa? The heliocentric eclipsing-binary fit of mfsite.py for the plates up to November 1926, with the
bright-end saturation cut and with exposures averaged, and with an error that counts plates, stars and light-curve templates as uncertain together.
usage: r4site.py [workers]   writes pilot/results/review4/site.json"""
import os,sys; H_=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H_,H_+'/..']; import bdpaths
NW=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 12; sys.argv=['x']; import mfsite as M, json,csv,time,numpy as np, r3exp as EX, lteb
from concurrent.futures import ProcessPoolExecutor
E,H,vc=M.E,M.H,M.E.vc; RUN=2; NB=40; NR=2000; HA,HC=M.D['Arequipa'],M.D['Chuquicamata']; f_=lambda v:float(v) if v not in('',None) else np.nan
def thin(r):
    m=np.array([f_(x['magcal_magdep']) for x in r]); l=np.array([f_(x['limiting_mag_local']) for x in r]); g=np.isfinite(m); return r if not g.any() else [x for x,k in zip(r,~(l-np.median(m[g])>6.)) if k]
def star(a):
    """{version: [(plate, curve)]} for one star, and curves from NB refitted templates for the version with both corrections. Selection as in ebshift.one."""
    v,boot=a; out={}; bs=[]
    try: r0=E.eb.curve(v['name'])
    except Exception: return v['name'],out,bs
    for cut in(0,1):
        r=[x for x in (thin(r0) if cut else r0) if x['magcal_magdep'] and x['series'] not in vc.NONBLUE]
        if not r: continue
        t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')); se=np.array([x['series'] for x in r]); no=np.array([int(x['plate_number']) for x in r]); y=2000+(t-2451545)/365.25; t=t+E.helio(t,v['ra'],v['dec']); T=EX.days(r)
        ok=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5); gr=np.full(len(t),-1)
        for g,(_,f) in enumerate(E.GR): gr[[bool(f(p,b,c)) for p,b,c in zip(se,no,y)]]=g
        k=np.where(ok&(gr<0)&~((se=='mf')&(y>1925)&(y<1929))&(abs(t-E.T0)<5000))[0]; P=np.where(ok&(gr==RUN))[0]
        if len(k)<(150 if v['type']=='EA' else 40) or not len(P): continue
        def curves(z,exp):
            if z is None: return None
            f,G,sd,_=z
            if np.ptp(G)<2.5*sd: return None
            o=[]
            for i in P:
                g=EX.average(G,EX.X4,T[i]*f)[0] if exp else G; l=np.log(.93*np.exp(-.5*((m[i]-g[(((t[i]+H/24-E.T0)*f)%1*400).astype(int)%400])/sd)**2)/sd/2.507+.07/6); o.append((se[i]+str(no[i]),l-l.max()))
            return o
        for exp in(0,1):
            z=EX.eb(lteb.template,v,t[k],m[k],E.T0,T[k]) if exp else lteb.template(v,t[k],m[k],E.T0); c=curves(z,exp)
            if c: out[cut,exp]=c
        if cut and boot and (1,1) in out:
            rg=np.random.default_rng(sum(map(ord,v['name'])))
            for _ in range(NB):
                q=np.sort(rg.choice(k,len(k))); c=curves(EX.eb(lteb.template,v,t[q],m[q],E.T0,T[q]),1)
                if c: bs.append([l.astype('f4') for _,l in c])      # a refit that fails the selection is left out
    return v['name'],out,bs
if __name__=='__main__':
    t0=time.time(); J={}
    for R in('rnd','tb','nw','.'):
        for v in json.load(open(f'{E.S}/{R}/show/ebvars.json')): J[v['name']]=v
    with ProcessPoolExecutor(NW) as ex: O=list(ex.map(star,[(v,1) for v in J.values()],chunksize=2))
    res={}; print('predicted: Arequipa %.3f h, Chuquicamata %.3f h'%(HA,HC))
    for c,n in(((0,0),'as published'),((1,0),'saturation cut'),((0,1),'exposures averaged'),((1,1),'both')):
        q=[(p,s,l) for s,o,_ in O for p,l in o.get(c,[])]; L=np.sum([x[2] for x in q],0); w=np.exp(L-L.max()); w/=w.sum(); mu=float((w*H).sum()); d=float(np.interp(HA,H,L)-np.interp(HC,H,L)); res[n]=dict(plates=len({x[0] for x in q}),stars=len({x[1] for x in q}),measurements=len(q),shift=mu,formal=float(np.sqrt((w*(H-mu)**2).sum())),A_minus_C=d)
        print('%-20s %3d plates %3d stars %4d measurements | shift %+.3f +- %.3f h | lnL(Arequipa)-lnL(Chuquicamata) = %+.1f'%(n,*[res[n][k] for k in('plates','stars','measurements','shift','formal','A_minus_C')]))
    S=[(s,[p for p,_ in o[1,1]],b) for s,o,b in O if (1,1) in o and b]; U=sorted({p for _,q,_ in S for p in q}); ix={p:i for i,p in enumerate(U)}; rg=np.random.default_rng(1926); w=(H>3)&(H<10); Hw=H[w]; X={}
    B=[(np.array([ix[p] for p in q]),np.array(b)[:,:,w]) for _,q,b in S]; print('stars with refitted templates',len(B),'; refits kept per star, median',np.median([len(b) for _,b in B]))
    for n,(rp,rs,rt) in dict(plates=(1,0,0),stars=(0,1,0),templates=(0,0,1),all=(1,1,1)).items():
        h=[];d=[]
        for _ in range(NR):
            cp=np.bincount(rg.integers(0,len(U),len(U)),minlength=len(U)) if rp else np.ones(len(U)); cs=np.bincount(rg.integers(0,len(B),len(B)),minlength=len(B)) if rs else np.ones(len(B)); L=np.zeros(w.sum())
            for (p,b),k in zip(B,cs):
                if k: L+=k*(cp[p]@(b[rg.integers(len(b))] if rt else b.mean(0)))
            h.append(Hw[int(np.argmax(L))]); d.append(np.interp(HA,Hw,L)-np.interp(HC,Hw,L))
        h,d=np.array(h),np.array(d); X[n]=dict(shift_median=float(np.median(h)),shift_lo=float(np.quantile(h,.025)),shift_hi=float(np.quantile(h,.975)),sd=float(1.4826*np.median(abs(h-np.median(h)))),share_A=float((d>0).mean()),d_lo=float(np.quantile(d,.025)),d_med=float(np.median(d)),d_hi=float(np.quantile(d,.975))); print('resampling %-9s shift %+.3f (95%% %+.3f to %+.3f), scatter %.3f h | prefers Arequipa in %.2f%%; A-C 95%% %.1f to %.1f'%(n,X[n]['shift_median'],X[n]['shift_lo'],X[n]['shift_hi'],X[n]['sd'],100*X[n]['share_A'],X[n]['d_lo'],X[n]['d_hi']))
    os.makedirs(bdpaths.RESULTS+'/review4',exist_ok=True); json.dump(dict(versions=res,resampling=X),open(bdpaths.RESULTS+'/review4/site.json','w'),indent=1); print(round(time.time()-t0),'s')
