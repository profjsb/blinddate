"""Two checks of the star-motion fit asked for by the referee, on every plate dated with it (46 Barron, 48 + 32 held-out, 150 random).
1. Information: the share of the stars' motion that the coordinate solution and the magnitude and colour terms cannot absorb (weighted sum of squares of the
   motions after projecting out all other columns, over the same after removing only the weighted mean), and the date error.
2. Starting map: the fit starts from DASCH's approximate positions, whose reduction may have used the logged date. Refit with that map shifted as if the
   archive had taken a date 50 yr later or earlier, and with only a straight-line map from it.
usage: epochcheck.py OUT.json [workers] [-new]   (-new: only the plates of Tests 4 and 5)"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,numpy as np
from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA; import wcsfit as W
def go(a):
    g,p,r,date=a; from astropy.time import Time; y=Time(date).decimalyear
    try:
        s=W.Fit(r,p); N=s.order() if s.t0 is not None else None; z=s.run(N) if N else None
        if z is None: return p,dict(group=g,dated=False)
        X=s.design(z['g'],z['d'],z['order']); V=(s.at(z['t']+1)-s.at(z['t']-1))[z['g']]/2; w=z['w']; P=(V-X@W.lsq(X,V,w))*w[:,None]; m=(V*w[:,None]**2).sum(0)/(w**2).sum(); Q=(V-m)*w[:,None]; o=dict(group=g,dated=True,err=z['t']-y,sig=1.7*max(z['formal'],z['jack']),formal=z['formal'],jack=z['jack'],n=z['n'],kept=float((P*P).sum()/(Q*Q).sum()))
        c=W.poly(s.u,3)@W.lsq(W.poly(s.u[z['d']],3),V,w); st=s.start.copy(); L=W.poly(s.u,1); lin=L@W.lsq(L,st,np.ones(len(L))); d=[]
        for q in(st+50*c,st-50*c,lin):
            s.start=q; s.t0=s.scan(); n2=s.order() if s.t0 is not None else None; k=s.run(n2) if n2 else None; d.append(None if k is None else k['t']-z['t'])
        o['shift']=d; return p,o
    except np.linalg.LinAlgError: return p,dict(group=g,dated=False)
if __name__=='__main__':
    yr={r['series']+r['platenum'].zfill(5):r['expdate'].rstrip('Z') for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate']}
    J=[('barron',r['plate'],S,yr[r['plate']]) for r in csv.DictReader(open(S+'/bar/barron_comparison.csv'))]
    for g,d in(('held-out 48','mf'),('held-out 32','w2'),('test 1','rnd'),('test 2','tb'),('test 3','nw'),('test 4','na'),('test 5','mo')): J+=[(g,q['plate'],f"{S}/{d}/fresh/{q['field']}",q['date']) for q in json.load(open(f'{S}/{d}/fresh/sample.json'))]
    if '-new' in sys.argv: J=[j for j in J if j[0] in('test 4','test 5')]; sys.argv.remove('-new')
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 8) as ex: R=list(ex.map(go,J))
    json.dump({p:o for p,o in R},open(sys.argv[1],'w')); ok=[o for _,o in R if o['dated']]; k=np.array([o['kept'] for o in ok]); s=np.array([o['sig'] for o in ok]); print('plates',len(R),'dated',len(ok),'| share of motion kept: min %.2f, 5%% %.2f, median %.2f'%(k.min(),np.quantile(k,.05),np.median(k)),'| date error: median %.2f, max %.2f yr'%(np.median(s),s.max()))
    for g in dict.fromkeys(o['group'] for o in ok): q=[o for o in ok if o['group']==g]; print('  %-12s n %2d kept min %.2f median %.2f, sigma max %.1f, |err|/sigma>3: %d'%(g,len(q),min(o['kept'] for o in q),np.median([o['kept'] for o in q]),max(o['sig'] for o in q),sum(abs(o['err'])>3*o['sig'] for o in q)))
    for i,n in enumerate(('map +50 yr','map -50 yr','straight-line map')): d=[o['shift'][i] for o in ok]; v=np.array([x for x in d if x is not None]); rel=np.array([abs(o['shift'][i])/o['sig'] for o in ok if o['shift'][i] is not None]); print('  %-18s refitted %d, lost %d, change: median %.4f, 95%% %.3f, max %.2f yr; largest change / sigma %.2f; above 0.1 yr: %d'%(n,len(v),len(d)-len(v),np.median(abs(v)),np.quantile(abs(v),.95),abs(v).max(),rel.max(),(abs(v)>.1).sum()))
