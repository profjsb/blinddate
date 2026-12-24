import bdpaths
import json,csv,math,subprocess,sys,os,time
from concurrent.futures import ThreadPoolExecutor
os.chdir(bdpaths.root(sys.argv[1] if len(sys.argv)>1 else 'web')); B='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/'
def curl(out,url,body=None,to=55):
    if os.path.exists(out) and os.path.getsize(out)>300: return 'cached'
    a=['curl','-s','-m',str(to),'-o',out,'-w','%{http_code}',url]
    if body: a+=['-X','POST','-H','content-type: application/json','-d',json.dumps(body)]
    return subprocess.run(a,capture_output=True,text=True).stdout
g=[r for r in csv.DictReader(open('gaia4.csv')) if r['pmra']]
for r in g:
    r['x']=(float(r['ra'])-130.1)*math.cos(math.radians(19.67)); r['y']=float(r['dec'])-19.67
    r['mu']=math.hypot(float(r['pmra']),float(r['pmdec']))
c=sorted([r for r in g if float(r['phot_g_mean_mag'])<13.5 and math.hypot(r['x'],r['y'])<1.1],key=lambda r:-r['mu'])
sel=[]
for r in c:
    if all(math.hypot(r['x']-s['x'],r['y']-s['y'])>0.33 for s in sel): sel.append(r)
    if len(sel)==6: break
json.dump([(float(r['ra']),float(r['dec']),r['mu'],float(r['phot_g_mean_mag'])) for r in sel],open('tiles.json','w'))
print([(round(r['mu']),r['phot_g_mean_mag'][:4]) for r in sel])
P=[l.split() for l in open('plates.txt')]
def tile(j):
    p,i,s=j; return curl(f't_{p}_{i}.json',B+'platephot',dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=float(s['ra']),center_dec_deg=float(s['dec'])))
jobs=[(p[0],i,s) for p in P if p[0][:2]!='rh' and p[0] not in('b02082','ac00123') for i,s in enumerate(sel)]
def lc(a): return a[0],curl(f'lc_{a[0]}.json',B+'lightcurve',dict(refcat='apass',ref_number=a[1],gsc_bin_index=a[2]))
def h(r): s=round(r/15*3600,1); return '%02d-%02d-%04.1f'%(s//3600,s%3600//60,s%60)
def d(v): s=round(v*3600); return '%02d-%02d-%02d'%(s//3600,s%3600//60,s%60)
def jpl():
    o=[]
    for n in ('mc35326','mc00350','i30090','rh09610','rh05820','rh15563'):
        p=[x for x in P if x[0]==n][0]; ra,de=float(p[5]),float(p[6]); w=4 if n[:2]=='rh' else 2.2; wr=w/math.cos(math.radians(de))
        u=(f'https://ssd-api.jpl.nasa.gov/sb_ident.api?sb-kind=a&mpc-code=802&obs-time={p[1]}&mag-required=true&vmag-lim=14.5&two-pass=true&suppress-first-pass=true'
           f'&fov-ra-lim={h(ra-wr)},{h(ra+wr)}&fov-dec-lim={d(de-w)},{d(de+w)}')
        t=time.time(); o.append((n,curl(f'id_{n}.json',u,to=60),round(time.time()-t,1)))
    return o
with ThreadPoolExecutor(1) as J, ThreadPoolExecutor(6) as X:
    fj=J.submit(jpl); l=[X.submit(lc,a) for a in (('SUDra',411375661671947,162442951),('RRGem',407213351305259,127843699))]
    r=list(X.map(tile,jobs)); print('tiles',len(jobs),{k:r.count(k) for k in set(r)}); print([x.result() for x in l]); print(fj.result())
