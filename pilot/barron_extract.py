"""Read true date, estimate and error bar for each plate out of the vector Figure 6 of Barron et al. 2008, then list DASCH
plates near M44 that had been scanned by May 2008 and whose logged date falls in the same plotted pixel."""
import bdpaths
import re,json,csv,sys,warnings,numpy as np
warnings.filterwarnings('ignore')
from astropy.time import Time
S=bdpaths.arg()
yr=lambda y:1900+(4618-y)/423*10      # axis ticks: 1900 at 4618, 2000 at 388
out=[]
for f,tag in(('f6a','science'),('f6b','low')):
    t=open(f'{S}/barron/src/{f}.eps').read(); t=t[t.index('%%Page:'):]
    X=[(int(a)+25,int(b)+25) for a,b,c,d in re.findall(r'^\s*(\d+)\s+(\d+) mt\s+(\d+)\s+(\d+) L$',t,re.M) if int(c)-int(a)==50 and int(d)-int(b)==50]
    X=[p for p in X if not(p[1] in(540,)and p[0]<1800)]   # drop the legend symbol
    O=[(int(a),int(b)) for a,b in re.findall(r'^\s*42\s+42\s+(\d+)\s+(\d+) FO',t,re.M)]
    O+=[(int(a)+33,int(b)+33) for a,b in re.findall(r'^0 -66 -66 0 0 66 66 0 (\d+) (\d+) 5 MP',t,re.M)]
    V=[(int(x),int(y),int(y)+int(d)) for d,x,y in re.findall(r'^0 (-\d+) (\d+) (\d+) 2 MP stroke',t,re.M)]
    for x,y in X:
        e=[b for a,b in O if abs(a-x)<5]; v=[(p,q) for a,p,q in V if abs(a-x)<5]
        out.append(dict(set=tag,true=yr(y),est=yr(e[0]) if e else None,lo=yr(v[0][0]) if v else None,hi=yr(v[0][1]) if v else None))
for tag in('science','low'):
    o=[x for x in out if x['set']==tag and x['est']]; d=np.array([x['est']-x['true'] for x in o]); h=[(x['hi']-x['lo'])/2 for x in o if x['lo']]
    ins=sum(x['lo']<=x['true']<=x['hi'] for x in o if x['lo'])
    print(tag,sum(x['set']==tag for x in out),'drawn',len(d),'mean %+.2f med|d| %.2f rms %.2f median half-bar %.1f inside %d'%(d.mean(),np.median(abs(d)),np.sqrt((d**2).mean()),np.median(h),ins))
R=[r for r in csv.DictReader(json.load(open(S+'/web/exps_m44.json'))) if r['expdate'] and r['scandate'] and r['scandate']<'2008-06' and r['series'] not in('rh','bm','i','dny','dnr')]
for r in R: r['yr']=Time(r['expdate'].rstrip('Z')).decimalyear
seen=sorted({(r['series']+r['platenum'].zfill(5),round(r['yr'],3),r['scandate'][:10],r['centerdist'],r['solnum'],r['limMagAtlas'],r['medianColortermApass']) for r in R},key=lambda a:a[1])
last=None
for x in out:
    m=[f"{s[0]}({(s[1]-x['true'])*365:+.0f}d,{s[3]}deg)" for s in seen if abs(s[1]-x['true'])<.02]
    f=lambda v:'%.2f'%v if v else '-'
    print(x['set'][:3],f(x['true']),f(x['est']),f(x['lo']),f(x['hi']),' '.join(m))
json.dump(out,open(S+'/barron/fig6.json','w'))
print(len(seen)); [print(*s) for s in seen]
