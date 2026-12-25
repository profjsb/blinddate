"""Post hoc: does the flow chart's asteroid count agree with what was on the random plates, and how many plates pass each rule? usage: rndcount.py R"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,csv,numpy as np
from scipy.stats import poisson
R=bdpaths.root(sys.argv[1]); sys.argv=['x',R]; src=open(bdpaths.code('pickrnd.py')).read().split('def draw')[0]; exec(src)
Q={q['plate']:q for q in json.load(open(R+'/fresh/sample.json'))}; a=[];b=[];c=[];d=[]
for r in csv.DictReader(open(R+'/show/random.csv')):
    if r['at_log_predicted']=='' : continue
    a.append(float(Q[r['plate']]['nexp'])); b.append(float(Q[r['plate']]['nfaint'])); c.append(int(r['at_log_predicted'])); d.append(int(r['at_log_matched']))
print('plates',len(a),'mean count: chart (m-0.7) %.2f, at m-1.9 %.2f, predicted on plate at logged time %.2f, matched %.2f'%tuple(map(np.mean,(a,b,c,d))),'matched/predicted %d/%d'%(sum(d),sum(c)),'plates with >=2 matched',sum(x>=2 for x in d))
f=sum(d)/sum(c)
for n in(2,3,4,5,6): print('expected',n,'P(>=2 matched) %.2f'%(1-poisson.cdf(1,n*f)))
from astropy.coordinates import SkyCoord
tot=0; K={}
for q in json.load(open(R+'/fields.json')):
    L=list(csv.DictReader(json.load(open(f"{R}/exps/{q['field']}.json")))); seen={}
    for r in L:
        if r['wcssource']=='imwcs' and r['solnum']=='0' and r['expdate']: seen.setdefault((r['series'],r['platenum']),r)
    tot+=len(seen); V=[(r,sc[r['series']]) for r in seen.values() if r['series'] in sc and r['limMagAtlas']]; B=abs(SkyCoord([float(r['ra']) for r,_ in V],[float(r['dec']) for r,_ in V],unit='deg').barycentrictrueecliptic.lat.deg)
    for (r,s),be in zip(V,B):
        m=float(r['limMagAtlas']); Ar=s['w_deg']*s['h_deg']; fine=s['asec_mm']<=450
        for nm,ls,nn in(('2 at m-0.7',.7,2),('4 at m-1.9',1.9,4)):
            if Ar*dens(be,m-ls)>=nn: K[nm,'any']=K.get((nm,'any'),0)+1; K[nm,'<=450']=K.get((nm,'<=450'),0)+(fine and m>=13)
print('solved plates',tot,{k:(v,'%.1f%%'%(100*v/tot)) for k,v in K.items()})
