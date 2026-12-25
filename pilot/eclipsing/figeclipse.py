"""Eclipses caught on the three example plates: light curves from other DASCH plates folded on the fitted period, the fitted dip, and the plate's own measurement at its logged time. usage: figeclipse.py S OUT"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import sys,json,re,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.time import Time
S,O=bdpaths.root(sys.argv[1]),sys.argv[2]; import ebclock as eb, varclock2 as vc
EX=[('i30090','RU Cnc'),('rh05820','AB Cnc'),('rh05820','UZ Cnc'),('mc35264','S Cnc')]; V={v['name']:v for v in json.load(open(S+'/show/ebvars.json'))}; PL=json.load(open(S+'/show/plates.json')); PM=json.load(open(S+'/show/pm.json'))
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.edgecolor':'#999999','text.color':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
f,ax=plt.subplots(1,4,figsize=(7.2,2.25))
for a,(p,n) in zip(ax,EX):
    v=V[n]; r=eb.curve(n); se=re.match('[a-z]+',p)[0]; no=int(p[len(se):]); tl=Time(PL[p][2].rstrip('Z')).jd; pm=PM[p]; s=1.7*max(pm['formal'],pm['jack'])*365.25; mu=2451545+(pm['t']-2000)*365.25; lo,hi=mu-3*s,mu+3*s
    own=[x for x in r if x['series']==se and int(x['plate_number'])==no][0]; m0=float(own['magcal_magdep']); r=[x for x in r if x['series'] not in vc.NONBLUE and not(x['series']==se and int(x['plate_number'])==no) and abs(float(x['date_jd'])-tl)>.5]
    t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')); g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(t>lo-5000)&(t<hi+5000)&(m>v['max']-1.5)&(m<v['max']+v['amp']+1.5)
    tc=.5*(lo+hi); fr,G,sd,nin=eb.template(v,t[g],m[g],tc); XX=np.arange(400)/400; p0=XX[int(np.argmax(G))]; h=lambda q:((((q-tc)*fr-p0+.5)%1)-.5)/fr*24
    x=h(t[g]); w=min(12.,.25*24/fr); k=abs(x)<w; a.plot(x[k],m[g][k],'.',ms=2.6,color='#b5b5b5'); q=np.linspace(-w,w,400); a.plot(q,np.interp((q/24*fr+p0)%1,XX,G,period=1),color='#257de0',lw=1.6); a.plot(h(tl),m0,'D',ms=6,color='#f47230',mec='white',mew=.7,zorder=5)
    a.set_xlim(-w,w); a.set_ylim(max(m0,np.percentile(m[g][k],99))+.25,np.percentile(m[g][k],1)-.25); a.set_title(f'{n}, P = {1/fr:.2f} d\n{p}, {PL[p][2][:4]}',fontsize=7.8); a.set_xlabel('Hours from mid-eclipse',fontsize=7.4); a.tick_params(labelsize=7)
    print(p,n,'P %.5f measured %.2f level %.2f template at logged time %.2f; %.1f h from mid-eclipse; scatter %.2f, points %d'%(1/fr,m0,np.median(G),np.interp((h(tl)/24*fr+p0)%1,XX,G,period=1),h(tl),sd,g.sum()))
ax[0].set_ylabel('Blue magnitude'); f.tight_layout(w_pad=.7); f.savefig(O+'/eclipse.pdf'); f.savefig(O+'/eclipse.png',dpi=190)
