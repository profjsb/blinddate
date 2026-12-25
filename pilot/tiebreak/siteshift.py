"""Southern series: do logged UTs suit Arequipa or Bloemfontein? For each plate, hour angle of the plate centre and Sun altitude at each site."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import json,csv,glob,collections,numpy as np
from astropy.time import Time
S=bdpaths.DATA; D={}
for f in glob.glob(S+'/*/exps/*.json')+glob.glob(S+'/web/e_*.json'):
    try: r=list(csv.DictReader(json.load(open(f))))
    except Exception: continue
    for x in r:
        if x['wcssource']=='imwcs' and x['solnum']=='0' and x['expdate'] and '1915'<=x['expdate'][:4]<='1935': D[x['series'],x['platenum']]=(x['expdate'].rstrip('Z'),float(x['ra']),float(x['dec']))
K=list(D); t=Time([D[k][0] for k in K]).jd; ra=np.array([D[k][1] for k in K]); de=np.array([D[k][2] for k in K]); yr=2000+(t-2451545)/365.25; se=np.array([k[0] for k in K])
def sun(jd):
    n=jd-2451545.; g=np.radians(357.528+.9856003*n); l=np.radians(280.46+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g); e=np.radians(23.439-4e-7*n); return np.degrees(np.arctan2(np.cos(e)*np.sin(l),np.cos(l))),np.degrees(np.arcsin(np.sin(e)*np.sin(l)))
def alt(lon,lat,ra,de): h=np.radians((280.46061837+360.98564736629*(t-2451545.)+lon-ra)%360); a,b=np.radians(lat),np.radians(de); return np.degrees(np.arcsin(np.sin(a)*np.sin(b)+np.cos(a)*np.cos(b)*np.cos(h)))
r,d=sun(t); sites=dict(Mass=(-71.1,42.4),Areq=(-71.5,-16.4),Bloem=(26.4,-29.)); ok={n:(alt(lo,la,r,d)<-6)&(alt(lo,la,ra,de)>5) for n,(lo,la) in sites.items()}
print(len(K),'plates 1915-1935'); print('series  years        n   possible at Areq only | Bloem only | both | neither')
for s in sorted(set(se)):
    if (se==s).sum()<40 or np.median(de[se==s])>10 and s not in('mf','a','b'): continue
    if not (ok['Bloem']&~ok['Areq']&~ok['Mass'])[se==s].any(): continue
    for a,b in((1915,1923),(1923,1925),(1925,1926),(1926,1926.5),(1926.5,1927),(1927,1928),(1928,1935)):
        m=(se==s)&(yr>=a)&(yr<b)
        if m.sum()>=8: A,B=ok['Areq'][m],ok['Bloem'][m]; print(f'{s:5s} {a:7.1f}-{b:7.1f} {m.sum():5d}   {np.sum(A&~B):5d} {np.sum(B&~A):5d} {np.sum(A&B):5d} {np.sum(~A&~B):5d}')
m=se=='mf'; o=np.argsort(t[m]); q=[(int(np.array(K)[m][i][1]),round(float(yr[m][i]),2),'A' if ok['Areq'][m][i] and not ok['Bloem'][m][i] else 'B' if ok['Bloem'][m][i] and not ok['Areq'][m][i] else '?') for i in o if 1922<yr[m][i]<1928.5]; print('mf sequence:',' '.join(f'{a}:{b}{c}' for a,b,c in q)[:3500])

n=np.array([int(k[1]) for k in K]); 
for a,b in((9000,10058),(10134,11001),(11023,12000)): m=(se=='mf')&(n>=a)&(n<=b); A,B=ok['Areq'][m],ok['Bloem'][m]; print('mf',a,b,'n',m.sum(),'Areq only',(A&~B).sum(),'Bloem only',(B&~A).sum(),'both',(A&B).sum(),'neither',(~A&~B).sum())
