"""Draw the sample of PROTOCOL-review.md, part C: as nwpick.py, without the condition on the expected number of asteroids. usage: napick.py .   (writes DATA/na)"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,random,sys,os,math,subprocess,collections,numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord
import astropy.units as u
S=bdpaths.arg(); rg=random.Random(20270116); sc=json.load(open(S+'/fresh/scales.json')); D=json.load(open(S+'/dens/density.json')); M=np.array(D['M']); A=np.array(D['ast']); BB=np.array(D['beta'])
m44=SkyCoord(130.1,19.67,unit='deg'); OLD=[SkyCoord(*map(float,q['field'].split('_')),unit='deg') for r in('rnd','tb','nw') for q in json.load(open(f'{S}/{r}/fields.json'))]; USED=set(json.load(open(S+'/nw/used.json')))|{q['plate'] for q in json.load(open(S+'/nw/sample.json'))}; os.makedirs(S+'/na/exps',exist_ok=True); CAP=8.
def dens(b,m):
    k=min(int(np.searchsorted(BB,abs(b),'right'))-1,len(A)-1); y=np.log10(A[k]); 
    if m<M[0]: q=np.polyfit(M[:5],y[:5],1); return 10**np.polyval(q,m)
    return 10**np.interp(m,M,y)
def exps(ra,de):
    o=f'{S}/na/exps/{ra:.2f}_{de:.2f}.json'
    for _ in range(5):
        try: return o,list(csv.DictReader(json.load(open(o))))
        except Exception: subprocess.run(['curl','-s','-m','90','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/queryexps','-H','content-type: application/json','-d',json.dumps(dict(ra_deg=ra,dec_deg=de)),'-o',o])
    raise SystemExit('fail '+o)
def draw(k):
    while 1:
        c=SkyCoord(lon=(36*k+36*rg.random())*u.deg,lat=(-20+40*rg.random())*u.deg,frame='barycentrictrueecliptic').icrs; ra,de=round(c.ra.deg,2),round(c.dec.deg,2)
        if SkyCoord(ra,de,unit='deg').separation(m44).deg<10 or min(ra,360-ra)<3 or min(SkyCoord(ra,de,unit='deg').separation(o).deg for o in OLD)<8: print('redraw position',ra,de); continue
        return ra,de
def eligible(R):
    solved=[r for r in R if r['wcssource']=='imwcs' and r['solnum']=='0' and r['expdate']]; ne=collections.Counter()
    seen=set()
    for r in R:
        if r['expdate'] and r['expnum'] not in('','-1'): seen.add((r['series'],r['platenum'],r['expnum']))
    for s,p,e in seen: ne[(s,p)]+=1
    E={}
    for r in solved:
        s=sc.get(r['series'])
        if not s or s['asec_mm']>450 or not r['limMagAtlas'] or float(r['limMagAtlas'])<13 or ne[(r['series'],r['platenum'])]!=1: continue
        if float(r['edgedist'])*10*s['asec_mm']/3600<1.02: continue
        w,h=min(CAP,s['w_deg']),min(CAP,s['h_deg']); b=SkyCoord(float(r['ra']),float(r['dec']),unit='deg').barycentrictrueecliptic.lat.deg; m=float(r['limMagAtlas']); n=w*h*dens(b,min(m-1.9,15.5))
        if r['series']+r['platenum'].zfill(5) not in USED: E[r['series']+r['platenum'].zfill(5)]=dict(ra=float(r['ra']),dec=float(r['dec']),beta=round(float(b),1),date=r['expdate'].rstrip('Z'),exptime=r['exptime'],lim=m,scale=round(s['asec_mm']),w=round(w,2),h=round(h,2),nexp=round(float(n),2))
    return len({(r['series'],r['platenum']) for r in solved}),E
out=[];st=[]
for k in range(10):
    while 1:
        ra,de=draw(k); o,R=exps(ra,de); tot,E=eligible(R); print(k,ra,de,'solved plates',tot,'eligible',len(E),flush=True)
        if len(E)>=3: break
    f=f'{ra:.2f}_{de:.2f}'; st.append(dict(field=f,solved=tot,eligible=len(E)))
    for p in rg.sample(sorted(E),3): out.append(dict(plate=p,field=f,group='rnd',**E[p]))
json.dump(out,open(S+'/na/sample.json','w'),indent=0); json.dump(st,open(S+'/na/fields.json','w'))
for o in out: print(o['plate'],o['field'],o['date'][:16],o['lim'],o['scale'],o['w'],o['h'],'beta',o['beta'],'N',o['nexp'],'exp',o['exptime'])
print('eligible fraction',sum(s['eligible'] for s in st)/sum(s['solved'] for s in st),'dup',len(out)-len({o['plate'] for o in out}),'tiles',sum(round(o['w']/.33)*round(o['h']/.33) for o in out))
