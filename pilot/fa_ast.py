import bdpaths
import json,re,sys,os,subprocess,time,csv,math,numpy as np,warnings; warnings.simplefilter('ignore')
from concurrent.futures import ThreadPoolExecutor
S=bdpaths.arg(); src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'daynight_veto.py')).read().split('sr,sd=sun(jd)')[0]; exec(src)
os.makedirs(S+'/fa',exist_ok=True); os.chdir(S+'/fa')
anyok=np.zeros(len(R),bool)
for la,lo in sites.values():
    a,b_=sun(jd); anyok|=(alt(jd,a,b_,la,lo)<-6)&(alt(jd,ra,de,la,lo)>0)
eps=np.radians(23.44); beta=np.degrees(np.arcsin(np.sin(de)*np.cos(eps)-np.cos(de)*np.sin(eps)*np.sin(ra)))
lim=np.array([float(x['limMagAtlas'] or 0) for x in R]); fa=np.array([x['series']=='fa' and x['solnum']=='0' for x in R]); yr=2000+(jd-2451545)/365.25
base=fa&(abs(beta)<9)&(lim>12)&(np.isin(yr.astype(int),[1949,1950,1954])); fl=np.where(base&~anyok)[0]; un=np.where(base&anyok)[0]
print('candidates flagged',len(fl),'unflagged',len(un)); rng=np.random.default_rng(3)
pick=[(i,'FLAG') for i in fl[np.argsort(-lim[fl])][:6]]+[(i,'ctrl') for i in rng.choice(un,min(3,len(un)),False)]
def h(r): s=round((r%360)/15*3600,1); return '%02d-%02d-%04.1f'%(s//3600,s%3600//60,s%60)
def d(v): s=round(abs(v)*3600); return ('M' if v<0 else '')+'%02d-%02d-%02d'%(s//3600,s%3600//60,s%60)
def hms(s): a=[float(x) for x in s.split(':')]; return 15*(a[0]+a[1]/60+a[2]/3600)
def dms(s): m=re.match(r"([+-]?)\s*(\d+)\s+(\d+)'([\d.]+)",s.strip()); v=float(m[2])+float(m[3])/60+float(m[4])/3600; return -v if m[1]=='-' else v
def phot(p,n,a,b):
    o=f'{p}_{n}.json'
    if not(os.path.exists(o) and os.path.getsize(o)>300): subprocess.run(['curl','-s','-m','40','-X','POST','https://api.starglass.cfa.harvard.edu/public/dasch/dr7/platephot','-H','content-type: application/json','-d',json.dumps(dict(plate_id=p,solution_number=0,refcat='atlas',center_ra_deg=a%360,center_dec_deg=b)),'-o',o])
    try: r=json.load(open(o)); return list(csv.DictReader(r)) if isinstance(r,list) else None
    except Exception: return None
T0=time.time(); futs=[]
with ThreadPoolExecutor(5) as ex:
    for i,tag in pick:
        if time.time()-T0>110: print('time budget reached'); break
        p=R[i]['series']+R[i]['platenum'].zfill(5); a,b=np.degrees(ra[i]),np.degrees(de[i]); o='id_'+p+'.json'; w=7
        if not(os.path.exists(o) and os.path.getsize(o)>300):
            u=f'https://ssd-api.jpl.nasa.gov/sb_ident.api?sb-kind=a&mpc-code=802&obs-time={jd[i]:.5f}&mag-required=true&vmag-lim=11.8&two-pass=true&suppress-first-pass=true&fov-ra-lim={h(a-w/math.cos(math.radians(b)))},{h(a+w/math.cos(math.radians(b)))}&fov-dec-lim={d(b-w)},{d(b+w)}'
            subprocess.run(['curl','-s','-m','45','-o',o,u])
        try: q=json.load(open(o)).get('data_second_pass',[])
        except Exception as e: print(p,'no JPL answer'); continue
        print(p,tag,R[i]['expdate'],'lim',lim[i],'asteroids',[(x[0].split('(')[0].strip(),x[6]) for x in q])
        for x in q:
            for s in(-12,0,12):
                A,D=hms(x[1]),dms(x[2]); vr,vd=float(x[7]),float(x[8]); aa=A+vr*s/3600/math.cos(math.radians(D)); dd=D+vd*s/3600
                futs.append((p,tag,x[0].split('(')[0].strip(),x[6],s,aa,dd,ex.submit(phot,p,x[0].split()[0]+f'_{s}',aa,dd)))
    for p,tag,n,V,s,aa,dd,f in futs:
        r=f.result()
        if not r: print(p,n,s,'no phot'); continue
        L=sorted((round(math.hypot((float(y['ra_deg'])-aa)*math.cos(math.radians(dd))*3600,(float(y['dec_deg'])-dd)*3600)),'cat' if y['ref_number'] else 'UNCAT',y['magcal_magdep'][:5]) for y in r if y['ra_deg'])
        un_=[z for z in L if z[1]=='UNCAT']; print(f'{p} {tag} {n:16s} V={V} shift {s:+3d}h nearest uncatalogued:',un_[:2],'| nearest any:',L[0],'| n',len(L),len(un_))
print('elapsed',round(time.time()-T0))
