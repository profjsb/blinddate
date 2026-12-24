"""Check of the filter step on M44: blue-plate templates of RR Lyrae stars, compared with what yellow and red plates measured.
Predicted amplitude ratio and colour offset come from Gaia's mean and peak-to-peak in BP, G and RP, interpolated in 1/wavelength. Also: how well do catalogue ephemerides hold at plate dates?"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,re,sys,glob,numpy as np
S=bdpaths.arg(); import varclock as vc
f=lambda v:float(v) if v.strip() else np.nan
def gaia():
    G=[]
    for o in glob.glob(S+'/gv/rr_*.tsv'):
        for l in open(o):
            x=l.rstrip('\n').split('\t')
            if len(x)==15 and x[0].strip().isdigit(): G.append([f(v) for v in x[1:]])
    return np.array(G)      # ra de pf epf p1o ep1o epG epBP G BP RP aG aBP aRP
WL=np.array([777.,622.,511.]); X=1/WL
def inband(r,lam):
    """mean magnitude and amplitude at wavelength lam: straight lines in 1/wavelength through RP, G, BP"""
    m=np.array([r[10],r[8],r[9]]); a=np.log(np.array([r[13],r[11],r[12]])); g=np.isfinite(m)&np.isfinite(a)
    if g.sum()<3: return np.nan,np.nan
    return np.polyval(np.polyfit(X,m,1),1/lam),np.exp(np.polyval(np.polyfit(X,a,1),1/lam))
LAMS={'dny':556.,'dsy':556.,'dnr':626.,'dsr':626.}      # Damon yellow and red cameras (our fitted medians for those filters)
def one(a):
    d0,v=a; i=v['i']; r=[x for x in csv.DictReader(json.load(open(f"{d0}/show/lc/{v['name'].replace(' ','_').replace('/','_')}.json"))) if x['date_jd'] and x['magcal_magdep']]
    t,m=vc.arr(r,'date_jd'),vc.arr(r,'magcal_magdep'); da,er=vc.arr(r,'time_accuracy_days'),np.nan_to_num(vc.arr(r,'magcal_local_rms'),nan=.5); se=np.array([x['series'] for x in r]); K=vc.CFG[v['type']][0]; good=(np.nan_to_num(da,nan=1)<=.02)&(er<.3)&(m>v['max']-1)&(m<v['max']+v['amp']+1.5); T=[]; E=[]; g1=G[i]
    def template(tc,g,pad):
        g=g&(abs(t-tc)<pad)
        if g.sum()<60: return None
        f0=1/v['P']; base=np.ptp(t[g]); fs=f0*(1+np.arange(-4e-5,4e-5,.12/base/f0)); q=fs[int(np.argmin([vc.rob(vc.design((t[g]-tc)*z,2),m[g])[1] for z in fs]))]; fs=q+np.linspace(-1,1,21)*.12/base; q=fs[int(np.argmin([vc.rob(vc.design((t[g]-tc)*z,K),m[g])[1] for z in fs]))]; c,_=vc.rob(vc.design((t[g]-tc)*q,K),m[g]); C=vc.design(np.linspace(0,1,400,endpoint=False),K)@c; sd=1.4826*np.median(abs(m[g]-vc.design((t[g]-tc)*q,K)@c)); return (q,c,C,sd) if np.ptp(C)>2*sd else None
    y=np.isin(se,list(LAMS)); j=good&y
    if j.sum()>=8:
        tc=np.median(t[j]); z=template(tc,good&~y,4500)
        if z:
            q,c,C,sd=z; ab=inband(g1,430)[1]
            for L in(556.,626.):
                w=j&np.array([LAMS.get(x)==L for x in se])
                if w.sum()>=4: T.append((v['name'],L,(vc.design((t[w]-tc)*q,K)@c-C.mean()).tolist(),(m[w]-C.mean()).tolist(),float(inband(g1,L)[1]/ab),float(np.ptp(C)),float(ab),float(C.mean()),float(inband(g1,430)[0]),float(inband(g1,475)[0])))
    tc=2429630.; z=template(tc,good&~y,5000)      # 1940
    if z:
        q,c,C,sd=z; tm=tc+np.linspace(0,1,400,endpoint=False)[int(np.argmin(C))]/q; ep=g1[7] if np.isfinite(g1[7]) else g1[6]
        for n,PP in(('Gaia period',g1[2] if np.isfinite(g1[2]) else g1[4]),('VSX period',v['P'])): x=(ep+2455197.5-tm)/PP; E.append((n,float(abs(x-round(x)))))
    return T,E
G=gaia()
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    J=[]
    for d0 in(S+'/rnd',S):
        for v in json.load(open(d0+'/show/vars.json')):
            if v['type'] in('RRAB','RRC'):
                d=np.hypot((G[:,0]-v['ra'])*np.cos(np.radians(v['dec'])),G[:,1]-v['dec'])*3600; k=int(np.argmin(d)); J+=[(d0,dict(v,i=k))] if d[k]<5 else []
    with ProcessPoolExecutor(8) as ex: O=list(ex.map(one,J,chunksize=4))
    T=[x for o in O for x in o[0]]; E=[x for o in O for x in o[1]]; print('stars matched to Gaia',len(J),'| distinct stars with yellow or red data',len({x[0] for x in T}),'measurements',sum(len(x[2]) for x in T))
    for L in(556.,626.):
        q=[x for x in T if x[1]==L]
        if not q: print(L,'none'); continue
        a,b=np.concatenate([x[2] for x in q]),np.concatenate([np.array(x[3])-np.median(np.array(x[3])-np.array(x[2])*x[4]) for x in q]); w=np.concatenate([[x[4]]*len(x[2]) for x in q])
        def fit(a,b):
            W=np.ones(len(a))
            for _ in range(30): z=(W*W*a*b).sum()/(W*W*a*a).sum(); W=1/np.sqrt(1+((b-a*z)/.15)**2)
            return z
        ix=[np.arange(len(q))]; rg=np.random.default_rng(1); of=np.cumsum([0]+[len(x[2]) for x in q]); B=[]
        for _ in range(300): u=np.concatenate([np.arange(of[k],of[k+1]) for k in rg.integers(0,len(q),len(q))]); B.append(fit(a[u],b[u]))
        off=np.array([np.median(np.array(x[3])-np.array(x[2])*x[4]) for x in q]); mad=lambda x:1.4826*np.median(abs(x-np.median(x))); print('%.0f nm: %d stars, %d measurements | measured/blue amplitude %.2f +- %.2f, Gaia predicts %.2f | mean offset from blue median %+.2f sd %.2f | scatter unscaled %.3f scaled %.3f'%(L,len(q),len(a),fit(a,b),np.std(B),np.median([x[4] for x in q]),np.median(off),mad(off),mad(b-a),mad(b-a*w)))
    u=list({x[0]:x for x in T}.values()); print('blue templates: amplitude DASCH/Gaia(430) median %.2f; mean DASCH-Gaia(430) %+.2f, -Gaia(475) %+.2f, sd %.2f'%(np.median([x[5]/x[6] for x in u]),np.median([x[7]-x[8] for x in u]),np.median([x[7]-x[9] for x in u]),np.std([x[7]-x[9] for x in u])))
    for n in('Gaia period','VSX period'): e=np.array([x[1] for x in E if x[0]==n]); print(n,'carried back to 1940: phase error median %.2f, within 0.1 for %.0f%% of %d'%(np.median(e),100*np.mean(e<.1),len(e)))
