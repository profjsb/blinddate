"""How the fast clocks read. (a) three asteroids on one plate against their predicted tracks, and the same sky two years later; (b) a pulsating star and an eclipsing binary; (c) every matched asteroid read as its own clock."""
from common import *; from astropy.io import fits; from astropy.wcs import WCS
f=plt.figure(figsize=(7.2,5.0)); G=f.add_gridspec(1,2,left=.062,right=.985,top=.915,bottom=.09,width_ratios=[1.42,1],wspace=.2); Lf=G[0].subgridspec(2,1,height_ratios=[2.32,1],hspace=.27); C=Lf[0].subgridspec(2,3,wspace=.05,hspace=.05)
d=load('tracks'); A={a['name'].split()[-1]:a for a in d['ast']}; HW=115.
def show(ax,fn,ra,dec):
    im=fits.getdata(fn).astype(float); w=WCS(fits.getheader(fn)); px=abs(fits.getheader(fn)['CD1_1'])*3600; x0,y0=w.all_world2pix(ra,dec,0); n=int(round(HW/px)); X0,Y0=int(round(float(x0))),int(round(float(y0))); big=im[Y0-3*n:Y0+3*n,X0-3*n:X0+3*n]; lo,hi=np.percentile(big,[1,99.6]); inv=np.median(big)>(lo+hi)/2
    ax.imshow(im,origin='lower',cmap='gray' if inv else 'gray_r',vmin=lo,vmax=hi,interpolation='nearest'); ax.set_xlim(X0-n,X0+n); ax.set_ylim(Y0-n,Y0+n); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_color('#bbbbbb')
    return w,px
for k,n in enumerate(('Themis','Antiope','Kressmannia')):
    a=A[n]; ra,dec=a['det']; ax=f.add_subplot(C[0,k]); w,px=show(ax,f'{DATA}/cutouts/mc35264_{n}.fits',ra,dec); T=np.array(a['tick'],float); x,y=w.all_world2pix(T[:,1],T[:,2],0); u=np.array([x[-1]-x[0],y[-1]-y[0]]); u/=np.hypot(*u); v=np.array([-u[1],u[0]]); v=v if v[1]>0 else -v; off=22/px
    at=lambda h:np.array([np.interp(h,T[:,0],x),np.interp(h,T[:,0],y)])+v*off
    e=d['exposure']/120.; p,q=at(-2.25),at(2.45); ax.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=TEAL,lw=1.2,mutation_scale=8,shrinkA=0,shrinkB=0)); p,q=at(-e),at(e); ax.plot([p[0],q[0]],[p[1],q[1]],color=TEAL,lw=4,solid_capstyle='butt')
    for h in(-2,-1,0,1,2): p=at(h); r=p+v*7/px; ax.plot([p[0],r[0]],[p[1],r[1]],color=TEAL,lw=1.2); s=p+v*17/px; ax.text(*s,f'{h:+d}' if h else '0',fontsize=6.4,ha='center',va='center',color='#00614f',fontweight='bold')
    ax.set_title(f'{n}, V = {a["V"]:.1f}',fontsize=7.4,loc='center',pad=3); ax.set_ylabel('1947 Jan 29' if k==0 else '',fontsize=7.4,labelpad=3)
    b=f.add_subplot(C[1,k]); show(b,f'{DATA}/cutouts/mc36280_{n}.fits',ra,dec); b.set_ylabel('1949 Feb 3' if k==0 else '',fontsize=7.4,labelpad=3); xm,ym=np.mean(b.get_xlim()),np.mean(b.get_ylim()); b.add_patch(plt.Circle((xm,ym),18/px,fill=False,ec=TEAL,lw=1.1)); print(n,'read %+.1f ± %.0f min, %.0f"/h'%(a['minutes'],a['sd'],a['speed']))
f.text(.018,.972,'(a) Asteroids, with hours from the logged time',fontsize=8.5,va='center')
LC=Lf[1].subgridspec(1,2,wspace=.33)
for k,(l,t,xl,c) in enumerate(zip(load('light_curves'),('(b) KQ Cnc, RR Lyrae star','AB Cnc, eclipsing binary'),('Hours from maximum','Hours from mid-eclipse'),(ORANGE,PURPLE))):
    ax=f.add_subplot(LC[k]); m=np.array(l['mag']); ax.plot(l['hours'],m,'.',ms=2.6,color='#b9b9b9'); ax.plot(l['curve_hours'],l['curve'],color=c,lw=1.7); ax.plot(l['plate_hours'],l['plate_mag'],'D',ms=6.5,color=INK,mec='white',mew=.8,zorder=5); ax.set_xlim(-l['half'],l['half']); a_,b_=np.percentile(m,[1,99]); ax.set_ylim(max(b_,l['plate_mag'])+.2,min(a_,l['plate_mag'])-.2) if k==0 else ax.set_ylim(14.75,12.45); ax.set_xlabel(xl,fontsize=7.4,labelpad=2); ax.tick_params(labelsize=7); ax.set_title(t,fontsize=8.2,x=-.19 if k==0 else 0)
    if k==0: ax.set_ylabel('Blue magnitude',fontsize=7.4,labelpad=1)
    else: ax.set_xticks([-5,0,5]); ax.annotate('plate rh05820,\nat its logged time',(.45,14.17),(1.9,14.12),fontsize=6.3,va='center',ha='left',arrowprops=dict(arrowstyle='-',color=TICK,lw=.6,shrinkB=2))
# (c) one row per plate, shortest exposure at the top
R=sorted(load('asteroid_times'),key=lambda r:(r['exposure'],r['year'])); x=f.add_subplot(G[1]); M=np.array([a['minutes'] for r in R for a in r['ast']]); E=np.array([r['exposure']/2 for r in R for _ in r['ast']]); n=len(R)
x.fill_betweenx(np.repeat(-np.arange(n),2)+np.tile([.5,-.5],n),-np.repeat([r['exposure']/2 for r in R],2),np.repeat([r['exposure']/2 for r in R],2),color='#d9f3ed',lw=0,zorder=1)
for i,r in enumerate(R):
    o=np.linspace(-.27,.27,len(r['ast'])) if len(r['ast'])>1 else [0]
    for a,j in zip(sorted(r['ast'],key=lambda a:a['minutes']),o): x.plot([max(a['minutes']-a['sd'],-64),min(a['minutes']+a['sd'],64)],[-i+j]*2,color='#7fcdbb',lw=.6,zorder=2); x.plot(a['minutes'],-i+j,'o',ms=3,color='#00866e',mec='white',mew=.3,zorder=3)
x.axvline(0,color=INK,lw=.8,zorder=2); x.set_xlim(-64,64); x.set_ylim(-n+.4,.8); x.set_yticks([]); x.spines['left'].set_visible(False); x.set_xticks([-60,-30,0,30,60]); x.set_xlabel('Minutes from the logged mid-exposure'); x.set_title(f'(c) {len(M)} asteroids, each read alone',x=0,pad=13); x.text(0,1.3,'shaded: the logged exposure',fontsize=6.4,ha='center',va='bottom',color='#444444')
ex=np.array([r['exposure'] for r in R])
for v,t in((15,'15 min'),(45,'45 min'),(60,'60 min'),(120,'120 min')): i=np.where(ex==v)[0]; print(v,'min:',len(i),'plates, rows',i.min(),i.max()) if len(i) else None
for t,i in(('exposure\n13–15 min',np.where(ex<=15)[0].mean()),('45 min',np.where(ex==45)[0].mean()),('60 min',np.where(ex==60)[0].mean())): x.text(-62,-i,t,fontsize=6.6,ha='left',va='center',color='#444444',linespacing=1.15)
x.text(-.02,.5,f'{n} plates, by length of exposure',transform=x.transAxes,rotation=90,ha='right',va='center',fontsize=7.4)
print('readings',len(M),'plates',n,'median |dt| %.1f min, sd %.1f, inside the exposure %d'%(np.median(abs(M)),M.std(),(abs(M)<=E).sum())); save(f,'fast_clocks')
