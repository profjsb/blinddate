import bdpaths
import json,csv,glob,sys,re,numpy as np,collections
from astropy.time import Time
S=bdpaths.arg(); al={}
for f in glob.glob(S+'/web/e_*.json'):
    for x in csv.DictReader(json.load(open(f))):
        if x['solnum'] not in(None,'-1','') and x['expdate'] and x['wcssource']=='imwcs': al[(x['series'],x['platenum'],x['mosnum'],x['solnum'],x['expnum'])]=x
R=list(al.values()); ds=[re.sub(r':60(\.\d*)?$',':59.9',x['expdate'].rstrip('Z')) for x in R]
jd=np.array([Time(d,format='isot',scale='utc').jd for d in ds]) if len(ds)<20 else Time(ds,format='isot',scale='utc').jd
ra=np.radians([float(x['ra']) for x in R]); de=np.radians([float(x['dec']) for x in R])
sites=dict(Cambridge=(42.38,-71.13),Arequipa=(-16.37,-71.55),Bloemfontein=(-29.04,26.40),Mandeville=(18.04,-77.5),MtJohn=(-43.99,170.47),Climax=(39.37,-106.2),LasCruces=(32.3,-106.8),Tololo=(-30.17,-70.8))
def sun(jd):
    n=jd-2451545.; g=np.radians(357.528+.9856003*n); l=np.radians(280.46+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g); e=np.radians(23.439-4e-7*n); return np.arctan2(np.cos(e)*np.sin(l),np.cos(l)),np.arcsin(np.sin(e)*np.sin(l))
def alt(jd,ra,de,lat,lon):
    st=np.radians((280.46061837+360.98564736629*(jd-2451545.)+lon)%360); la=np.radians(lat); return np.degrees(np.arcsin(np.sin(la)*np.sin(de)+np.cos(la)*np.cos(de)*np.cos(st-ra)))
sr,sd=sun(jd); ok=np.zeros(len(R),bool); day=np.ones(len(R),bool)
for la,lo in sites.values():
    s=alt(jd,sr,sd,la,lo); a=alt(jd,ra,de,la,lo); ok|=(s<-6)&(a>0)
el=np.degrees(np.arccos(np.clip(np.sin(de)*np.sin(sd)+np.cos(de)*np.cos(sd)*np.cos(ra-sr),-1,1)))
print('solved+dated exposures',len(R),'impossible from every Harvard-era site',(~ok).sum(),'%.2f%%'%(100*np.mean(~ok)),'elongation<20deg',(el<20).sum())
b=[(R[i]['series']+R[i]['platenum'].zfill(5),R[i]['expdate'],R[i]['exptime'],round(float(el[i]))) for i in np.where(~ok)[0]]; b.sort(); print(len({x[0] for x in b}),'plates;',collections.Counter(re.match('[a-z]+',x[0])[0] for x in b).most_common(8)); print(b[:: max(1,len(b)//10)][:10])
json.dump(b,open(S+'/comb_flags.json','w'))
# selectivity of the comb for M44 from Cambridge
t=np.arange(2420000.5,2420365.75,1/144); r,d=sun(t); f=(alt(t,r,d,42.38,-71.13)<-12)&(alt(t,np.radians(130.1),np.radians(19.67),42.38,-71.13)>20); print('M44/Cambridge: allowed fraction of all hours in a year %.3f'%f.mean())
dn=f.reshape(-1,144).any(1) if len(f)%144==0 else np.array([f[i:i+144].any() for i in range(0,len(f),144)]); print('  nights allowed',dn.sum(),'of',len(dn),'; mean window on an allowed night %.1f h'%(f.sum()/6/dn.sum()))
