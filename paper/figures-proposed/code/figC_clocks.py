"""How the fast clocks read. (a) three asteroids on one plate against their predicted tracks, and the same sky two years later; (b) a pulsating star and an eclipsing binary; (c) every matched asteroid read as its own clock."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../pilot')); import bdpaths
import sys,json,re,glob; from common import *; from astropy.io import fits; from astropy.wcs import WCS; from astropy.time import Time
import ebclock as eb, varclock2 as vc
f=plt.figure(figsize=(7.2,4.9)); G=f.add_gridspec(1,2,left=.062,right=.985,top=.915,bottom=.09,width_ratios=[1.42,1],wspace=.33); Lf=G[0].subgridspec(2,1,height_ratios=[2.32,1],hspace=.27); C=Lf[0].subgridspec(2,3,wspace=.05,hspace=.05)
d=json.load(open(DATA+'/clock/mc35264.json')); A={a['name'].split()[-1]:a for a in d['ast']}; HW=115.
def show(ax,fn,ra,dec):
    im=fits.getdata(fn).astype(float); w=WCS(fits.getheader(fn)); px=abs(fits.getheader(fn)['CD1_1'])*3600; x0,y0=w.all_world2pix(ra,dec,0); n=int(round(HW/px)); X0,Y0=int(round(float(x0))),int(round(float(y0))); big=im[Y0-3*n:Y0+3*n,X0-3*n:X0+3*n]; lo,hi=np.percentile(big,[1,99.6]); inv=np.median(big)>(lo+hi)/2
    ax.imshow(im,origin='lower',cmap='gray' if inv else 'gray_r',vmin=lo,vmax=hi,interpolation='nearest'); ax.set_xlim(X0-n,X0+n); ax.set_ylim(Y0-n,Y0+n); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_color('#bbbbbb')
    return w,px
for k,n in enumerate(('Themis','Antiope','Kressmannia')):
    a=A[n]; ra,dec=a['det']; ax=f.add_subplot(C[0,k]); w,px=show(ax,f'{S}/show/cut/mc35264_{n}.fits',ra,dec); T=np.array(a['tick'],float); x,y=w.all_world2pix(T[:,1],T[:,2],0); u=np.array([x[-1]-x[0],y[-1]-y[0]]); u/=np.hypot(*u); v=np.array([-u[1],u[0]]); v=v if v[1]>0 else -v; off=22/px
    at=lambda h:np.array([np.interp(h,T[:,0],x),np.interp(h,T[:,0],y)])+v*off
    e=d['exp']/120.; p,q=at(-2.25),at(2.45); ax.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=TEAL,lw=1.2,mutation_scale=8,shrinkA=0,shrinkB=0)); p,q=at(-e),at(e); ax.plot([p[0],q[0]],[p[1],q[1]],color=TEAL,lw=4,solid_capstyle='butt')
    for h in(-2,-1,0,1,2):
        p=at(h); r=p+v*7/px; ax.plot([p[0],r[0]],[p[1],r[1]],color=TEAL,lw=1.2); s=p+v*17/px; ax.text(*s,f'{h:+d}' if h else '0',fontsize=6.4,ha='center',va='center',color='#00614f',fontweight='bold')
    ax.set_title(f'{n}, V = {a["V"]:.1f}',fontsize=7.4,loc='center',pad=3); ax.set_ylabel('1947 Jan 29' if k==0 else '',fontsize=7.4,labelpad=3)
    b=f.add_subplot(C[1,k]); show(b,f'{DATA}/cutouts/mc36280_{n}.fits',ra,dec); b.set_ylabel('1949 Feb 3' if k==0 else '',fontsize=7.4,labelpad=3); z=b.transData; xm,ym=np.mean(b.get_xlim()),np.mean(b.get_ylim()); b.add_patch(plt.Circle((xm,ym),18/px,fill=False,ec=TEAL,lw=1.1)); print(n,'read %+.1f ± %.0f min, %.0f"/h'%(a['minutes'],a['sd'],a['speed']))
f.text(.018,.972,'(a) Asteroids, with hours from the logged time',fontsize=8.5,va='center')
# (b) light curves in hours
P=json.load(open(S+'/show/plates.json')); PM=json.load(open(S+'/show/pm.json')); LC=Lf[1].subgridspec(1,2,wspace=.33)
def win(p): pm=PM[p]; s=1.7*max(pm['formal'],pm['jack'])*365.25; mu=2451545+(pm['t']-2000)*365.25; return mu-3*s,mu+3*s
def split(r,p):
    se=re.match('[a-z]+',p)[0]; no=int(p[len(se):]); tl=Time(P[p][2].rstrip('Z')).jd; own=[x for x in r if x['series']==se and int(x['plate_number'])==no][0]; return tl,float(own['magcal_magdep']),[x for x in r if x['series'] not in vc.NONBLUE and not(x['series']==se and int(x['plate_number'])==no) and abs(float(x['date_jd'])-tl)>.5]
def panel(ax,p,n,kind):
    V={v['name']:v for v in json.load(open(S+('/show/vars.json' if kind=='p' else '/show/ebvars.json')))}[n]; lo,hi=win(p); tc=.5*(lo+hi)
    r=eb.curve(n) if kind=='e' else [x for x in __import__('csv').DictReader(json.load(open(f"{S}/show/lc/{n.replace(' ','_')}.json"))) if x['date_jd']]; tl,m0,r=split(r,p); t,m,e,dt=(vc.arr(r,c) for c in('date_jd','magcal_magdep','magcal_local_rms','time_accuracy_days')); g=np.isfinite(m)&(np.nan_to_num(e,nan=.5)<.4)&(np.nan_to_num(dt,nan=1)<=.02)&(t>lo-5000)&(t<hi+5000)&(m>V['max']-1.5)&(m<V['max']+V['amp']+1.5); t,m=t[g],m[g]
    if kind=='e': fr,Gm,sd,_=eb.template(V,t,m,tc)
    else:
        K=5; base=np.ptp(t); f0=1/V['P']; fs=f0*(1+np.arange(-4e-5,4e-5,.12/base/f0)); fr=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,2),m)[1] for q in fs]))]; fs=fr+np.linspace(-1,1,21)*.12/base; fr=fs[int(np.argmin([vc.rob(vc.design((t-tc)*q,K),m)[1] for q in fs]))]; c,_=vc.rob(vc.design((t-tc)*fr,K),m); Gm=vc.design(np.linspace(0,1,400,endpoint=False),K)@c; sd=1.4826*np.median(abs(m-vc.design((t-tc)*fr,K)@c))
    X=np.arange(400)/400; p0=X[int(np.argmax(Gm) if kind=='e' else np.argmin(Gm))]; h=lambda q:((((q-tc)*fr-p0+.5)%1)-.5)/fr*24; w=12/fr if kind=='p' else min(6.,12/fr); k=abs(h(t))<w; ax.plot(h(t)[k],m[k],'.',ms=2.6,color='#b9b9b9'); q=np.linspace(-w,w,500); ax.plot(q,np.interp((q/24*fr+p0)%1,X,Gm,period=1),color=ORANGE if kind=='p' else PURPLE,lw=1.7); ax.plot(h(tl),m0,'D',ms=6.5,color=INK,mec='white',mew=.8,zorder=5)
    ax.set_xlim(-w,w); a_,b_=np.percentile(m[k],[1,99]); ax.set_ylim(max(b_,m0)+.2,min(a_,m0)-.2); ax.set_xlabel('Hours from '+('maximum' if kind=='p' else 'mid-eclipse'),fontsize=7.4,labelpad=2); ax.tick_params(labelsize=7); print(p,n,'P %.4f d, measured %.2f, curve at logged time %.2f, scatter %.2f, points %d'%(1/fr,m0,np.interp((h(tl)/24*fr+p0)%1,X,Gm,period=1),sd,k.sum())); return 1/fr
star=sys.argv[1:3] if len(sys.argv)>2 else ('rh05820','KQ Cnc')
a1,a2=f.add_subplot(LC[0]),f.add_subplot(LC[1]); per=panel(a1,star[0],star[1],'p'); a1.set_title(f'(b) {star[1]}, RR Lyrae star',fontsize=8.2,x=-.19); a1.set_ylabel('Blue magnitude',fontsize=7.4,labelpad=1); panel(a2,'rh05820','AB Cnc','e'); a2.set_title('AB Cnc, eclipsing binary',fontsize=8.2)
a2.annotate('plate rh05820,\nat its logged time',(.45,14.17),(1.9,14.12),fontsize=6.3,va='center',ha='left',arrowprops=dict(arrowstyle='-',color=TICK,lw=.6,shrinkB=2)); a2.set_ylim(14.75,12.45)
# (c) single-asteroid clocks
R=[]
for fn in glob.glob(DATA+'/clock/*.json'):
    q=json.load(open(fn)); p=q['plate']; off=390.6 if p=='mf10523' else 0
    if q['root']!='.':
        z=json.load(open(f"{S}/{q['root']}/show/lt_{p}.json"))['both']; top=max(x[0] for c in('mirror','flip','rot') for x in json.load(open(f"{S}/{q['root']}/show/lt_{p}_{c}.json"))['null'])
        if not(z['margin']>=4 and z['nmatch']>=1 and z['peak']>=top and abs(z['minus_log']-off/1440)<.5): continue
    if q['ast']: R.append((p,Time(q['logged'],format='jd').iso[:4],q['exp'],[(a['minutes']-off,a['sd']) for a in q['ast']]))
R.sort(key=lambda r:(-len(r[3]),r[1])); x=f.add_subplot(G[1]); M=np.array([m for r in R for m,_ in r[3]]); E=np.array([r[2]/2 for r in R for _ in r[3]])
for i,(p,y,e,L) in enumerate(R):
    x.barh(-i,e,left=-e/2,height=.74,color='#d9f3ed',lw=0,zorder=1); o=np.linspace(-.24,.24,len(L)) if len(L)>1 else [0]
    for (m,s),j in zip(sorted(L),o): x.plot([max(m-s,-64),min(m+s,64)],[-i+j]*2,color='#7fcdbb',lw=.7,zorder=2); x.plot(m,-i+j,'o',ms=3.1,color='#00866e',mec='white',mew=.3,zorder=3)
x.axvline(0,color=INK,lw=.8,zorder=2); x.set_xlim(-64,64); x.set_ylim(-len(R)+.4,.7); x.set_yticks([-i for i in range(len(R))],[f'{r[0]}{"*" if r[0]=="mf10523" else ""}  {r[1]}' for r in R],fontsize=5.8); x.tick_params(axis='y',length=0,pad=1); x.set_xticks([-60,-30,0,30,60]); x.set_xlabel('Minutes from the logged mid-exposure'); x.set_title(f'(c) {len(M)} asteroids, each read alone',x=-.36,pad=13); x.text(0,.95,'shaded: the logged exposure',fontsize=6.4,ha='center',va='bottom',color='#444444')
print('readings',len(M),'plates',len(R),'median |dt| %.1f min, sd %.1f, inside the exposure %d'%(np.median(abs(M)),M.std(),(abs(M)<=E).sum()))
save(f,'C_reading_time')
