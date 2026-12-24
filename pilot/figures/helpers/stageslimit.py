"""Successive fitting of one plate: proper motion -> night comb -> variables -> asteroids, each multiplying the posterior on a 5-min grid.
usage: stages.py S plate Vlim_asteroids"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..')); import bdpaths
import sys,json,io,contextlib,numpy as np
S,p,Vl=bdpaths.root(sys.argv[1]),sys.argv[2],sys.argv[3]; import ltpuls
from astropy.time import Time
P=json.load(open(S+'/show/plates.json'))[p]; pm=json.load(open(S+'/show/pm.json'))[p]; tru=Time(P[2].rstrip('Z')).jd
s=1.7*max(pm['formal'],pm['jack'])*365.25; mu=2451545+(pm['t']-2000)*365.25; dt=1/288.; tg=np.arange(mu-3*s,mu+3*s,dt); ra,de=np.radians(P[0]),np.radians(P[1])
def sun(jd):
    n=jd-2451545.; g=np.radians(357.528+.9856003*n); l=np.radians(280.46+.9856474*n)+np.radians(1.915)*np.sin(g)+np.radians(.02)*np.sin(2*g); e=np.radians(23.439-4e-7*n); return np.arctan2(np.cos(e)*np.sin(l),np.cos(l)),np.arcsin(np.sin(e)*np.sin(l))
def alt(jd,ra,de,lat,lon):
    st=np.radians((280.46061837+360.98564736629*(jd-2451545.)+lon)%360); la=np.radians(lat); return np.degrees(np.arcsin(np.sin(la)*np.sin(de)+np.cos(la)*np.cos(de)*np.cos(st-ra)))
LAT,LON=42.4,-71.3            # the Cambridge and Oak Ridge stations differ by < 0.5 deg
r,d=sun(tg); comb=(alt(tg,r,d,LAT,LON)<-12)&(alt(tg,ra,de,LAT,LON)>20); i0=int(np.argmin(abs(tg-tru)))
print(p,'logged',P[2],'| night comb keeps %.1f%% of hours; logged time allowed: %s'%(100*comb.mean(),comb[i0]))
def summ(name,L):
    w=np.exp(L-L.max()); w/=w.sum(); o=np.argsort(-w); c=np.cumsum(w[o]); k=o[:np.searchsorted(c,.95)+1]; inb=i0 in set(k.tolist()) or bool(np.any(abs(k-i0)<=1)); b=tg[int(np.argmax(L))]; med=tg[np.searchsorted(np.cumsum(w),.5)]; nights=len(np.unique(np.floor(tg[k]-.2)))
    q=dict(stage=name,days95=float(len(k)*dt),nights95=int(nights),span95=float(tg[k].max()-tg[k].min()+dt),best_minus_logged_d=float(b-tru),median_minus_logged_d=float(med-tru),logged_inside95=inb,best=Time(b,format='jd').iso[:16]); print('  %-14s 95%% set %10.3f d on %5d nights, spanning %8.2f d; best %s (%+.3f d); median %+.1f d; logged inside %s'%(name,q['days95'],nights,q['span95'],q['best'],b-tru,med-tru,inb)); return q
out=[]; L=-.5*((tg-mu)/s)**2; out.append(summ('proper motion',L)); L=L+np.where(comb,0,-np.log(1e6)); out.append(summ('night comb',L)); Lc=L.copy()
V=ltpuls.clock(S,p,tg)
for t in ('M','RRAB','RRC','HADS'):
    for n,(l,ty) in V.items():
        if ty==t: L=L+l
out.append(summ('pulsating',L)); import lteb
EB=lteb.clock(S,p,tg)
for n,(l,ty) in EB.items(): L=L+l
print('   eclipsing binaries used',len(EB),'| EA faint enough to be in eclipse:',[(n,)+tuple(np.round(q[1:],3).tolist()) for n,q in lteb.INFO.items() if q[0]=='EA' and q[6]-q[7]>2.5*q[3]])
Le=Lc.copy()
for n,(l,ty) in EB.items(): Le=Le+l
summ('eclipsing only',Le); out.append(summ('variables',L)); Lv=L.copy()
ns={'__file__':__file__}; av=sys.argv; sys.argv=['x',S,p,Vl]
with contextlib.redirect_stdout(io.StringIO()): exec(open(bdpaths.code('astmatch.py')).read().split('# candidate instants')[0],ns)
sys.argv=av; a=np.full(len(tg),-50.); m=np.where(comb&(tg>ns['tg'][0])&(tg<ns['tg'][-1]))[0]; a[m]=[ns['score'](tg[i]) for i in m]; L=Lv+a; out.append(summ('asteroids',L)); summ('ast, no var.',Lc+a)
b=tg[int(np.argmax(L))]; f=ns['score'](b,True); print('   asteroids predicted %d, matched:'%len(f[1]),[(str(q[0]),q[1],q[2]) for q in f[1] if q[2]<12]); print('   unmatched:',[(str(q[0]),q[1]) for q in f[1] if q[2]>=12][:12])
# posterior in minutes around the best time
x=np.arange(-120,121)/1440.; y=np.array([ns['score'](b+q) for q in x]); w=np.exp(y-y.max()); w/=w.sum(); mm=(w*x).sum(); sd=np.sqrt((w*(x-mm)**2).sum()); print('   final %s +- %.1f min; minus logged %+.1f min'%(Time(b+mm,format='jd').iso[:16],sd*1440,(b+mm-tru)*1440))
# collapse the posteriors to daily bins for the figure
D=np.floor(tg-tg[0]).astype(int); day=[]
for q in(-.5*((tg-mu)/s)**2,Lc,Lv,L): w=np.exp(q-q.max()); w/=w.sum(); day.append(np.bincount(D,w).tolist())
json.dump(dict(plate=p,logged=tru,pm=dict(t=pm['t'],sig=s/365.25),comb=float(comb.mean()),stages=out,final=b+mm,final_sd_min=sd*1440,final_minus_logged_min=(b+mm-tru)*1440,day0=float(tg[0]),daily=day,matches=[(str(q[0]),q[1],q[2]) for q in f[1]]),open(f'{bdpaths.WORK}/stage/stage_{p}.json','w'))

h=np.arange(-240,241,2)/1440.; json.dump(dict(minutes=(h*1440).tolist(),score=[float(ns['score'](tru+q)) for q in h],npul=len(V),neb=len(EB),pul=sorted(V),eb=sorted(EB)),open(f'{bdpaths.WORK}/stage/score_{p}.json','w'))
