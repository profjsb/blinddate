"""PROTOCOL-review5.md, check 4: how far does leaving out parallax move the star-motion date? Every plate dated with the final fit is fitted again with Gaia's parallaxes added to the
star positions for the season of the logged date. usage: r5parallax.py [workers]   writes pilot/results/review5/parallax.json"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/..']; import bdpaths
import csv,json,numpy as np, wcsfit as W; from concurrent.futures import ProcessPoolExecutor
S=bdpaths.DATA
def go(a):
    g,p,r,date,sc=a; from astropy.time import Time; from astropy.coordinates import get_body_barycentric; T=Time(date)
    try:
        s=W.Fit(r,p); N=s.order() if s.t0 is not None else None; z=s.run(N) if N else None
        if z is None: return p,None
        q={(round(float(x['ra']),7),round(float(x['dec']),7)):float(x['parallax']) for x in csv.DictReader(open(r+'/bar/g4.csv')) if x['parallax'] not in('','null')}; w=np.array([q.get((round(a,7),round(b,7)),np.nan) for a,b in s.G[:,:2]]); have=float(np.isfinite(w).mean()); w=np.nan_to_num(w)/1000      # arcsec
        X,Y,Z=get_body_barycentric('earth',T,ephemeris='builtin').xyz.to('au').value; ra,de=np.radians(s.G[:,0]),np.radians(s.G[:,1]); d=np.c_[X*np.sin(ra)-Y*np.cos(ra),X*np.cos(ra)*np.sin(de)+Y*np.sin(ra)*np.sin(de)-Z*np.cos(de)]*w[:,None]; at=s.at; s.at=lambda t:at(t)+d; s.t0=s.scan(); k=s.run(s.order())
        return p,dict(group=g,scale=sc,lim=None,t=float(z['t']),sig=1.7*float(max(z['formal'],z['jack'])),dt=None if k is None else float(k['t']-z['t']),err0=float(z['t']-T.decimalyear),err1=None if k is None else float(k['t']-T.decimalyear),have=have,med=float(np.median(np.hypot(*d.T))))
    except np.linalg.LinAlgError: return p,None
if __name__=='__main__':
    sc=json.load(open(S+'/fresh/scales.json')); yr={r['series']+r['platenum'].zfill(5):r['expdate'].rstrip('Z') for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate']}; J=[('M44',r['plate'],S,yr[r['plate']]) for r in csv.DictReader(open(S+'/bar/barron_comparison.csv'))]
    for g,d in(('held-out','mf'),('held-out','w2'),*((x,x) for x in('rnd','tb','nw','na','mo'))): J+=[(g,q['plate'],f"{S}/{d}/fresh/{q['field']}",q['date']) for q in json.load(open(f'{S}/{d}/fresh/sample.json'))]
    J=[j+(sc[j[1].rstrip('0123456789')]['asec_mm'],) for j in J]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 11) as ex: R={p:o for p,o in ex.map(go,J) if o}
    os.makedirs(bdpaths.RESULTS+'/review5',exist_ok=True); json.dump(R,open(bdpaths.RESULTS+'/review5/parallax.json','w'),indent=0); q=[o for o in R.values() if o['dt'] is not None]; print('plates',len(J),'dated',len(R),'refitted',len(q),'; share of stars with a parallax, median %.3f; displacement of the median star %.4f arcsec'%(np.median([o['have'] for o in q]),np.median([o['med'] for o in q])))
    def rep(n,k):
        if k: d=np.array([o['dt'] for o in k]); s=np.array([o['sig'] for o in k]); print('  %-34s %3d plates: |change| median %.3f, 95%% %.3f, largest %.2f yr; in sigma, median %.3f, largest %.2f; mean change %+.3f; median |error| %.3f -> %.3f'%(n,len(k),np.median(abs(d)),np.quantile(abs(d),.95),abs(d).max(),np.median(abs(d)/s),(abs(d)/s).max(),d.mean(),np.median([abs(o['err0']) for o in k]),np.median([abs(o['err1']) for o in k])))
    rep('all',q); rep('sigma below 10 yr',[o for o in q if o['sig']<10]); rep('M44',[o for o in q if o['group']=='M44']); rep('away from M44, up to 110"/mm',[o for o in q if o['group']!='M44' and o['scale']<=110]); rep('110 to 205"/mm',[o for o in q if o['group']!='M44' and 110<o['scale']<=205]); rep('over 205"/mm',[o for o in q if o['group']!='M44' and o['scale']>205])
