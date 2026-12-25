"""How often did Harvard's observers expose near a bright Moon? Each logged exposure is compared with the same field, site and sidereal time on the
other nights within 14 days, so only the Moon differs. The plates of the blind tests are left out. Writes DATA/moon/habits.npz. usage: habits.py"""
import moonlib as L,bdpaths,json,csv,glob,collections,numpy as np
from astropy.time import Time
D=bdpaths.DATA; sc=json.load(open(D+'/fresh/scales.json')); T=set(); S={}
for r in('rnd','tb','nw','na'): T|={q['plate'] for q in json.load(open(f'{D}/{r}/fresh/sample.json'))}
F=[f for r in('rnd','tb','nw','na') for f in glob.glob(f'{D}/{r}/exps/*.json')]+glob.glob(D+'/ff/*_*.json')+glob.glob(D+'/ff/exps/*.json')
for f in F:
    try: R=list(csv.DictReader(json.load(open(f))))
    except Exception: continue
    for r in R:
        if r.get('wcssource')!='imwcs' or r['solnum']!='0' or not r['expdate'] or 'T' not in r['expdate']: continue
        p=r['series']+r['platenum'].zfill(5)
        if p in T or (r['series']=='mf' and 10104<=int(r['platenum'])<=11002): continue
        S.setdefault((p,r['expnum']),(r['series'],r['expdate'].rstrip('Z'),float(r['ra']),float(r['dec']),float(r['exptime'] or 0),float(r['limMagAtlas'] or 'nan')))
V=list(S.values()); ser=np.array([v[0] for v in V]); jd=Time([v[1] for v in V]).jd; ra,de,ex,lim=(np.array([v[i] for v in V]) for i in(2,3,4,5)); sca=np.array([sc[s]['asec_mm'] if s in sc else 999 for s in ser])
yr=2000+(jd-2451545)/365.25; st={k:L.state(jd,ra,de,k) for k in L.SITES}; ok={k:(st[k]['sun']<-6)&(st[k]['alt']>10) for k in st}; so=np.where(yr<1927.3,ok['A'],ok['B']); site=np.empty(len(V),'U1'); tab={}
for s in set(ser):      # hemisphere of a series by majority of the exposures that only one hemisphere could take
    m=ser==s; n=(ok['N']&~so&m).sum(); a=(so&~ok['N']&m).sum(); tab[s]=(int(n),int(a)); site[m]='N' if n>=a else 'S'
site=np.where(site=='S',np.where(yr<1927.3,'A','B'),site); la,lo=np.array([L.SITES[s] for s in site]).T
k=np.arange(-14,15); C=L.state(jd[:,None]+k*.99726957,ra[:,None],de[:,None],(la[:,None],lo[:,None])); good=(C['sun']<-12)&(C['alt']>20); keep=good[:,14]; print(len(V),'exposures;',keep.sum(),'pass the night limits at their site')
np.savez(D+'/moon_habits.npz',ser=ser[keep],jd=jd[keep],ex=ex[keep],lim=lim[keep],sca=sca[keep],good=good[keep],site=site[keep],ra=ra[keep],de=de[keep],**{a:C[a][keep].astype('f4') for a in('alt','malt','sep','pa','ill','dV')}); print({s:tab[s] for s in sorted(tab,key=lambda s:-sum(tab[s]))[:16]})
